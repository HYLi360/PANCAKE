#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import itertools
import json
from types import SimpleNamespace

import pytest

from pancake.multigenome import (
    AtomFamily,
    AtomInstance,
    UniquePartitionError,
    dual_channels,
)
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome


def _entries(channel, genome, chromosome):
    return channel.sequences[genome][chromosome]


def _repeated_result():
    panel = Panel(
        Gene("A", f"A_{index:03d}", "chr", index)
        for index in range(1, 10)
    )
    panel = Panel(
        list(panel.genes.values())
        + [Gene("B", f"B_{index:03d}", "chr", index) for index in range(1, 9)]
    )
    block = make_block(
        panel,
        "A",
        "B",
        "chr",
        "chr",
        [("A_001", "B_001"), ("A_002", "B_001")]
        + [
            (f"A_{index:03d}", f"B_{index - 1:03d}")
            for index in range(3, 10)
        ],
    )
    return run_multigenome(
        panel,
        [block],
        [("A", "B")],
        max_rounds=0,
        cut_rule="order",
        allow_copies=True,
        copy_genomes={"A", "B"},
    )


def test_dual_channels_keep_full_graph_and_mark_plain_exclusions(tmp_path):
    result = _repeated_result()
    channels = dual_channels(result)
    full_entries = _entries(channels.full, "A", "chr")
    plain_entries = _entries(channels.plain, "A", "chr")
    plain_atoms = [entry for entry in plain_entries if entry["kind"] == "atom"]
    excluded = [entry for entry in plain_entries if entry.get("reason")]

    assert channels.full.complete is True
    assert channels.plain.complete is False
    assert len(full_entries) == 1
    assert full_entries[0]["unit_status"] == "ambiguous"
    assert plain_atoms == []
    assert len(excluded) == 1
    assert excluded[0]["status"] == "unknown"
    assert excluded[0]["reason"] == "non_plain_unit_excluded"
    assert excluded[0]["covered_by"] == [
        full_entries[0]["atom_id"],
        full_entries[0]["instance_id"],
    ]
    assert _entries(channels.plain, "B", "chr")[0]["unit_status"] == "segment"
    with pytest.raises(UniquePartitionError) as error:
        dual_channels(result, require_unique_partition=True)
    assert error.value.violations["non_plain_instances"] == 1
    assert error.value.violations["repeated_column_instances"] == 1

    result.write(tmp_path)
    assert (tmp_path / "plain_sequences.json").is_file()
    assert (tmp_path / "full_sequences.json").is_file()
    manifest = json.loads((tmp_path / "channels_manifest.json").read_text())
    assert manifest["plain"]["complete"] is False
    assert manifest["full"]["complete"] is True
    assert manifest["full"]["units"] == 2
    assert manifest["plain"]["excluded_units_marked_unknown"] == {"ambiguous": 1}
    run_manifest = json.loads((tmp_path / "run_manifest.json").read_text())
    output_names = {row["path"] for row in run_manifest["outputs"]}
    assert {"plain_sequences.json", "full_sequences.json", "channels_manifest.json"} <= output_names


def test_unique_partition_accepts_clean_linear_result():
    panel = Panel(
        Gene(genome, f"{genome}_{index:03d}", "chr", index)
        for genome in ("A", "B", "C")
        for index in range(1, 41)
    )
    blocks = [
        make_block(
            panel,
            first,
            second,
            "chr",
            "chr",
            [
                (f"{first}_{index:03d}", f"{second}_{index:03d}")
                for index in range(1, 41)
            ],
        )
        for first, second in itertools.combinations(("A", "B", "C"), 2)
    ]
    result = run_multigenome(
        panel, blocks, list(itertools.combinations(("A", "B", "C"), 2)), max_rounds=0
    )

    channels = dual_channels(result, require_unique_partition=True)

    assert channels.partition_violations == {}
    assert channels.full.unit_count == 3
    assert channels.plain.unit_count == 3


def test_unique_partition_rejects_overlapping_loci():
    instances = [
        AtomInstance(
            instance_id=f"SI_{index}",
            atom_id=f"S_{index}",
            genome="A",
            chromosome="chr",
            start_order=start,
            end_order=end,
            columns=(index - 1, index),
            genes=(),
            orientation="+",
            copy_status="single",
            unit_status="segment",
            repeat_profile_id=f"SR_{index}",
            column_multiplicity=((f"C_{index}", 1),),
        )
        for index, (start, end) in enumerate(((1, 10), (5, 15)), start=1)
    ]
    result = SimpleNamespace(
        atoms=SimpleNamespace(
            families=[
                AtomFamily(
                    instance.atom_id,
                    frozenset({f"C_{index}"}),
                    (f"C_{index}",),
                    [instance],
                )
                for index, instance in enumerate(instances, start=1)
            ],
            sequences={
                "A": {
                    "chr": [
                        {
                            "kind": "atom",
                            "atom_id": instance.atom_id,
                            "instance_id": instance.instance_id,
                            "unit_status": "segment",
                            "start_order": instance.start_order,
                            "end_order": instance.end_order,
                        }
                        for instance in instances
                    ]
                }
            },
        ),
        parameters={},
    )

    with pytest.raises(UniquePartitionError) as error:
        dual_channels(result, require_unique_partition=True)

    assert error.value.violations == {"overlap_loci": [("A", "chr")]}
