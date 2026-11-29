import pytest

from storca.ir_contracts import (IntrinsicIRCondition, intrinsic_condition_compatibility,
                                 assert_partition_separation)


def sample(**updates):
    values = dict(observable="napierian_absorption_coefficient_cm-1", phase="liquid",
                  composition={"CO": 1}, temperature_K=299.15, pressure_bar=1,
                  resolution_cm_1=2, apodization="norton-beer-medium")
    values.update(updates)
    return IntrinsicIRCondition(**values).as_dict()


def test_intrinsic_comparison_needs_no_path_and_does_not_hide_unknown_sample_state():
    a = sample()
    assert intrinsic_condition_compatibility(a, a)["quantitative_comparison_allowed"]
    result = intrinsic_condition_compatibility(a, sample(pressure_bar=None))
    assert not result["quantitative_comparison_allowed"]
    assert result["unknown_or_unspecified"] == ["pressure_bar"]


def test_coefficient_conventions_and_sample_composition_cannot_be_conflated():
    a = sample()
    assert intrinsic_condition_compatibility(a, sample(
        observable="decadic_absorption_coefficient_cm-1"))["mismatches"] == ["observable"]
    assert "composition" in intrinsic_condition_compatibility(a, sample(composition={"CCO": 1}))["mismatches"]
    with pytest.raises(ValueError):
        sample(temperature_K=float("nan"))


def test_exposed_identity_and_analog_groups_cannot_leak_into_holdout():
    entries = [dict(id="old", smiles="CO", partition="development_unassigned"),
               dict(id="new", smiles="CO", partition="holdout")]
    with pytest.raises(ValueError, match="multiple benchmark partitions"):
        assert_partition_separation(entries)
    entries[1]["smiles"] = "CCO"
    for entry in entries:
        entry["chemical_group"] = "small-alcohol"
    with pytest.raises(ValueError, match="Chemical group"):
        assert_partition_separation(entries)
