import numpy as np
import pytest

from hcp_generator import (
    ELEMENTS,
    IDEAL_C_OVER_A,
    coordination_numbers,
    generate_hcp,
    nearest_neighbour_distance,
    shell_summary,
)


def test_atom_count_and_inside_box():
    pos, box = generate_hcp(reps=(3, 2, 2))
    assert len(pos) == 4 * 3 * 2 * 2
    assert np.all(pos >= 0) and np.all(pos < box)


def test_ideal_nearest_neighbour_equals_a():
    for a in (1.0, 3.209):
        pos, box = generate_hcp(a=a)
        assert nearest_neighbour_distance(pos, box) == pytest.approx(a)


def test_ideal_coordination_number_is_12_everywhere():
    pos, box = generate_hcp()
    cn, _ = coordination_numbers(pos, box)
    assert set(cn.tolist()) == {12}


def test_ideal_first_shell_is_single_distance():
    pos, box = generate_hcp()
    shell = shell_summary(pos, box, 0)
    assert list(shell.values()) == [12]


def test_layer_spacing_is_half_c():
    a = 2.0
    pos, _ = generate_hcp(a=a)
    z = np.unique(np.round(pos[:, 2], 8))
    assert np.allclose(np.diff(z), a * IDEAL_C_OVER_A / 2)


def test_magnesium_first_shell_splits_6_plus_6():
    a, c = ELEMENTS["Mg"]
    pos, box = generate_hcp(a=a, c_over_a=c / a)
    shell = shell_summary(pos, box, 0, tol=0.05)
    assert sorted(shell.values()) == [6, 6]


def test_zinc_needs_larger_tolerance():
    a, c = ELEMENTS["Zn"]
    pos, box = generate_hcp(a=a, c_over_a=c / a)
    cn5, _ = coordination_numbers(pos, box, tol=0.05)
    cn12, _ = coordination_numbers(pos, box, tol=0.12)
    assert set(cn5.tolist()) == {6}
    assert set(cn12.tolist()) == {12}


def test_small_supercell_is_rejected():
    pos, box = generate_hcp(reps=(1, 1, 1))
    with pytest.raises(ValueError):
        coordination_numbers(pos, box)


def test_invalid_input():
    with pytest.raises(ValueError):
        generate_hcp(a=-1.0)
    with pytest.raises(ValueError):
        generate_hcp(reps=(0, 1, 1))
