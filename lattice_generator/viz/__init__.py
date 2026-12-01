"""
Visualization subpackage for lattice_generator.
"""
from lattice_generator.viz.palettes import (
    COINCIDENT_COLOR,
    GRAIN1_COLOR,
    GRAIN2_COLOR,
    LAYER_COLOR_PALETTE,
    SHAPE_PALETTE,
    get_color_for_layer,
    get_shape_for_label,
)
from lattice_generator.viz.plot_2d import plot_plan_view, plot_side_view
from lattice_generator.viz.plot_3d import plot_3d_structure

__all__ = [
    "plot_plan_view",
    "plot_side_view",
    "plot_3d_structure",
    "SHAPE_PALETTE",
    "LAYER_COLOR_PALETTE",
    "GRAIN1_COLOR",
    "GRAIN2_COLOR",
    "COINCIDENT_COLOR",
    "get_shape_for_label",
    "get_color_for_layer",
]
