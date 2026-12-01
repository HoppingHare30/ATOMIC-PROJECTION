"""
Script to generate high-resolution sample publication figures (dpi=300).

Generates:
1. figures/fcc_111.png: FCC (111) plan view with 4 distinct layers, stacking labels,
   2D primitive cell, projected crystal axes, direction labels, origin star, info box, scale bar.
2. figures/fcc_100.png: FCC (100) plan view with same elements.
3. figures/bcc_110.png: BCC (110) plan view with same elements.
4. figures/sigma5_bicrystal.png: Sigma 5 (36.87 deg about [001]) on (001) with Grain 1,
   Grain 2, coincident sites, red dashed CSL cell, and misorientation info box.
5. figures/sigma3_bicrystal.png: Sigma 3 (60.00 deg about [111]) on (111) with same elements.
"""
from __future__ import annotations

import os
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from lattice_generator.core.lattice import generate_supercell
from lattice_generator.core.plane import validate_and_reduce, unit_normal
from lattice_generator.core.projection import orthonormal_basis, project_2d, crystal_axis_projections, format_miller_direction
from lattice_generator.core.density import true_spacing, planar_density
from lattice_generator.core.cell2d import find_inplane_vectors
from lattice_generator.core.layers import assign_layers, stacking_sequence, stacking_period
from lattice_generator.core.bicrystal import build_bicrystal, get_csl_preset
from lattice_generator.viz.plot_2d import plot_plan_view


def generate_single_crystal_figure(
    structure: str,
    h: int,
    k: int,
    l: int,
    output_path: Path,
    n_layers: int = 4,
    radius: int = 3,
) -> None:
    h_red, k_red, l_red = validate_and_reduce(h, k, l)
    e1, e2, n_hat = orthonormal_basis(h_red, k_red, l_red)

    d_true = true_spacing(structure, h_red, k_red, l_red)
    rho = planar_density(structure, h_red, k_red, l_red)
    v1_3d, v2_3d = find_inplane_vectors(structure, h_red, k_red, l_red)
    v1_2d = project_2d(v1_3d, e1, e2)
    v2_2d = project_2d(v2_3d, e1, e2)

    atoms = generate_supercell(structure, radius)
    layers = assign_layers(atoms, h_red, k_red, l_red)

    # Select n_layers starting near z=0
    non_neg_keys = sorted([key for key in layers.keys() if key >= 0])
    selected_keys = non_neg_keys[:n_layers] if len(non_neg_keys) >= n_layers else sorted(layers.keys())[:n_layers]

    subset_indices: list[int] = []
    layer_keys_flat: list[int] = []
    subset_layers: dict[int, list[int]] = {}

    for k_val in selected_keys:
        idxs = layers[k_val]
        subset_layers[k_val] = idxs
        for idx in idxs:
            subset_indices.append(idx)
            layer_keys_flat.append(k_val)

    subset_atoms = atoms[subset_indices]
    stacking_labels = stacking_sequence(
        subset_layers,
        atoms,
        v1_3d,
        v2_3d,
        structure=structure,
        h=h_red,
        k=k_red,
        l=l_red,
    )

    proj = project_2d(subset_atoms, e1, e2)
    u = proj[:, 0]
    v = proj[:, 1]

    axes_info = crystal_axis_projections(h_red, k_red, l_red)
    period_str, period_len, _ = stacking_period(structure, h_red, k_red, l_red)

    fig, ax = plt.subplots(figsize=(8.0, 7.5))
    plot_plan_view(
        u,
        v,
        layer_keys_flat,
        stacking_labels=stacking_labels,
        v1_2d=v1_2d,
        v2_2d=v2_2d,
        title=f"{structure.upper()} ({h_red} {k_red} {l_red}) Plan View (Period: {period_str})",
        ax=ax,
        u_crystal_dir=axes_info["u_direction"],
        v_crystal_dir=axes_info["v_direction"],
        crystal_axes=axes_info,
        v1_label=format_miller_direction(v1_3d),
        v2_label=format_miller_direction(v2_3d),
        hkl=(h_red, k_red, l_red),
        d_hkl=d_true,
        rho_hkl=rho,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {output_path}")


def generate_bicrystal_figure(
    structure: str,
    h: int,
    k: int,
    l: int,
    preset_name: str,
    output_path: Path,
    radius: int = 4,
) -> None:
    h_red, k_red, l_red = validate_and_reduce(h, k, l)
    R = get_csl_preset(preset_name)
    b_res = build_bicrystal(structure, h_red, k_red, l_red, R, N=radius, removal_alpha=0.45)

    e1 = b_res["e1"]
    e2 = b_res["e2"]
    positions = b_res["positions"]
    proj = project_2d(positions, e1, e2)
    u = proj[:, 0]
    v = proj[:, 1]

    csl_v1_2d = project_2d(b_res["csl_v1_3d"], e1, e2)
    csl_v2_2d = project_2d(b_res["csl_v2_3d"], e1, e2)

    v1_3d, v2_3d = find_inplane_vectors(structure, h_red, k_red, l_red)
    v1_2d = project_2d(v1_3d, e1, e2)
    v2_2d = project_2d(v2_3d, e1, e2)

    d_true = true_spacing(structure, h_red, k_red, l_red)
    rho = planar_density(structure, h_red, k_red, l_red)
    axes_info = crystal_axis_projections(h_red, k_red, l_red)

    axis_arr = b_res["axis"]
    axis_str = f"{axis_arr[0]:.2f} {axis_arr[1]:.2f} {axis_arr[2]:.2f}"

    fig, ax = plt.subplots(figsize=(8.0, 7.5))
    plot_plan_view(
        u,
        v,
        b_res["layer_keys"],
        grain_ids=b_res["grain_ids"],
        coincident_mask=b_res["coincident_mask"],
        v1_2d=v1_2d,
        v2_2d=v2_2d,
        csl_v1_2d=csl_v1_2d,
        csl_v2_2d=csl_v2_2d,
        title=f"Bicrystal Plan View — {structure.upper()} ({h_red} {k_red} {l_red}) Σ{b_res['sigma']}",
        ax=ax,
        u_crystal_dir=axes_info["u_direction"],
        v_crystal_dir=axes_info["v_direction"],
        crystal_axes=axes_info,
        v1_label=format_miller_direction(v1_3d),
        v2_label=format_miller_direction(v2_3d),
        hkl=(h_red, k_red, l_red),
        d_hkl=d_true,
        rho_hkl=rho,
        sigma=b_res["sigma"],
        theta_deg=b_res["theta_deg"],
        axis_str=axis_str,
        boundary_type=b_res["boundary_type"],
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {output_path}")


def main() -> None:
    project_root = Path(__file__).resolve().parent.parent
    figures_dir = project_root / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)

    print("Generating Figure 1: FCC (111)...")
    generate_single_crystal_figure("fcc", 1, 1, 1, figures_dir / "fcc_111.png", n_layers=4)

    print("Generating Figure 2: FCC (100)...")
    generate_single_crystal_figure("fcc", 1, 0, 0, figures_dir / "fcc_100.png", n_layers=4)

    print("Generating Figure 3: BCC (110)...")
    generate_single_crystal_figure("bcc", 1, 1, 0, figures_dir / "bcc_110.png", n_layers=4)

    print("Generating Figure 4: Sigma 5 Bicrystal...")
    generate_bicrystal_figure("fcc", 0, 0, 1, "sigma5_001", figures_dir / "sigma5_bicrystal.png")

    print("Generating Figure 5: Sigma 3 Bicrystal...")
    generate_bicrystal_figure("fcc", 1, 1, 1, "sigma3_111", figures_dir / "sigma3_bicrystal.png")

    print("All 5 figures generated successfully at 300 DPI.")


if __name__ == "__main__":
    main()
