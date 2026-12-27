"""Miscellaneous tests."""

import microgen


def test_operations() -> None:
    """Test operations on shapes."""
    elem = microgen.Box(center=(0.5, 0.5, 0.5), dim=(1, 1, 1))
    shape1 = elem.generate_cad()
    phase1 = microgen.Phase.from_cad(shape1)

    elem = microgen.Box(center=(0, 0, 0), dim=(0.5, 0.5, 0.5))
    shape2 = elem.generate_cad()
    microgen.rescale(shape2, 2.0)

    microgen.cut_phase_by_shape_list(phase_to_cut=phase1, shapes=[shape2])

    microgen.cut_phases_by_shape(phases=[phase1], cut_obj=shape2)

    rve = microgen.Rve(dim=1, center=(0.5, 0.5, 0.5))
    microgen.repeat_shape(shape1, rve, grid=(2, 2, 2))
