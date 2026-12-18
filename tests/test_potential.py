#!/usr/bin/env python3
"""
Unit and regression tests for potential.py (non-AMOEBA / core functionality).

Requires only NumPy and MDAnalysis (no OpenMM dependency).
Run with:
    python tests/test_potential.py
"""

from __future__ import annotations

import math
import os
import sys
import tempfile
import numpy as np

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_DIR not in sys.path:
    sys.path.insert(0, REPO_DIR)

import potential as pot


def test_triclinic_volume():
    """Verify exact orthorhombic and hexagonal (gamma=120 deg) unit-cell volumes."""
    v_orth = pot._triclinic_box_volume_A3([60.0, 70.0, 100.0, 90.0, 90.0, 90.0])
    assert abs(v_orth - 60.0 * 70.0 * 100.0) < 1e-9

    v_hex = pot._triclinic_box_volume_A3([60.0, 60.0, 100.0, 90.0, 90.0, 120.0])
    v_hex_exp = 60.0 * 60.0 * math.sin(math.radians(120.0)) * 100.0
    assert abs(v_hex - v_hex_exp) < 1e-8, f"got {v_hex}, expected {v_hex_exp}"
    print("[PASS] test_triclinic_volume")


def test_cic_slice_invariance():
    """Verify CIC binning preserves exact charge & dipole at any grid spacing (nb=25..500)."""
    Lz = 20.0
    Area = 64.0
    # Two opposite-polarity dipole sheets at non-grid-aligned positions
    z_pts = np.array([10.09, 9.97, 0.01, 0.13])
    x_pts = np.array([3.12, 3.12, 3.12, 3.12])
    q_pts = np.array([+1.0, -1.0, +1.0, -1.0])
    conv = pot.ELEMENTARY_CHARGE / (pot.EPSILON_0 * 1e-9)
    dv_exact = (0.12 / Area) * conv

    for nb in (25, 50, 100, 500):
        i0, i1, w0, w1 = pot._cic_1d_prep(z_pts, Lz, nb)
        vol = Area * (Lz / nb)
        rho = pot._cic_1d_bin(i0, i1, w0, w1, q_pts, nb) / vol
        phi, _ = pot.integrate_poisson_fourier(rho * pot.CHARGE_DENSITY_TO_SI, nb, (Lz / nb) * 1e-9)
        zg = (np.arange(nb) + 0.5) * (Lz / nb)
        dv = phi[(zg >= 13.0) & (zg <= 17.0)].mean() - phi[(zg >= 3.0) & (zg <= 7.0)].mean()
        assert abs(dv - dv_exact) / dv_exact < 1e-3, f"CIC 1D nb={nb}: got {dv:.6f} vs {dv_exact:.6f}"

    # 2D bilinear CIC lateral sum must equal 1D CIC identically
    nx, nz = 20, 40
    idxs, ws = pot._cic_2d_prep(x_pts, z_pts, 8.0, Lz, nx, nz)
    g2d = pot._cic_2d_bin(idxs, ws, q_pts, nx, nz)
    i0, i1, w0, w1 = pot._cic_1d_prep(z_pts, Lz, nz)
    g1d = pot._cic_1d_bin(i0, i1, w0, w1, q_pts, nz)
    assert np.max(np.abs(g2d.sum(axis=0) - g1d)) < 1e-14
    print("[PASS] test_cic_slice_invariance")


def test_circular_com_across_pbc():
    """Verify circular COM stays centered even when a bilayer straddles z = 0 / Lz."""
    class _DummyGroup:
        def __init__(self, zs, masses):
            self.positions = np.column_stack([np.zeros(len(zs)), np.zeros(len(zs)), zs])
            self.masses = np.array(masses, dtype=np.float64)

    L = 100.0
    # Slab centered at z = 0.5 A, split across z = 99..100 and 0..2 A
    zs = np.array([98.5, 99.5, 0.5, 1.5, 2.5])
    com = pot._circular_com_1d(_DummyGroup(zs, np.ones(len(zs))), 2, L)
    assert abs(com - 0.5) < 1e-6, f"Expected circular COM 0.5 A, got {com}"

    # Verify centered positions map cleanly around L/2 = 50.0 A
    shifted = (zs - com + L / 2.0) % L
    assert np.all((shifted > 47.0) & (shifted < 53.0))
    print("[PASS] test_circular_com_across_pbc")


def test_1d_2d_consistency_and_rectangular_grid():
    """Verify 2D Fourier map (with rectangular N1 x N2 CIC grid) laterally averages to 1D."""
    wb_dir = os.path.join(REPO_DIR, "systems", "WATERBOXES", "PURE")
    tpr = os.path.join(wb_dir, "eq.tpr")
    pdb = os.path.join(wb_dir, "em-c.pdb")
    if not (os.path.exists(tpr) and os.path.exists(pdb)):
        print("[SKIP] test_1d_2d_consistency_and_rectangular_grid (sample system missing)")
        return

    with tempfile.TemporaryDirectory(prefix="mpt_main_test_") as tmp:
        out_1d = os.path.join(tmp, "pot1d.xvg")
        out_2d = os.path.join(tmp, "pot2d.dat")
        pot.compute_potential(
            tpr_file=tpr, traj_file=pdb,
            output_potential=out_1d,
            output_charge=os.path.join(tmp, "chg1d.xvg"),
            output_field=os.path.join(tmp, "fld1d.xvg"),
            n_slices=40, center=True, xvg_format="none",
        )
        pot.compute_potential_2d(
            tpr_file=tpr, traj_file=pdb, plane="XZ",
            output_potential=out_2d,
            output_charge=os.path.join(tmp, "chg2d.dat"),
            n_slices=[24, 40], center=True,
        )
        p1 = np.loadtxt(out_1d)[:, 1]
        p2 = np.loadtxt(out_2d)[:, 2].reshape(24, 40)
        err = float(np.max(np.abs(p2.mean(axis=0) - p1)))
        assert err < 1e-5, f"2D X-avg vs 1D mismatch: {err}"
        print(f"[PASS] test_1d_2d_consistency_and_rectangular_grid (24x40 X-avg vs 1D err={err:.2e} V)")


def test_classical_mode_preserved():
    """Verify -classical NGP mode continues to work cleanly."""
    wb_dir = os.path.join(REPO_DIR, "systems", "WATERBOXES", "PURE")
    tpr = os.path.join(wb_dir, "eq.tpr")
    pdb = os.path.join(wb_dir, "em-c.pdb")
    if not (os.path.exists(tpr) and os.path.exists(pdb)):
        print("[SKIP] test_classical_mode_preserved (sample system missing)")
        return

    with tempfile.TemporaryDirectory(prefix="mpt_class_test_") as tmp:
        out_c = os.path.join(tmp, "pot_cl.xvg")
        pot.compute_potential(
            tpr_file=tpr, traj_file=pdb,
            output_potential=out_c,
            output_charge=os.path.join(tmp, "chg_cl.xvg"),
            output_field=os.path.join(tmp, "fld_cl.xvg"),
            n_slices=50, classical=True, sachs=True, xvg_format="none",
        )
        arr = np.loadtxt(out_c)
        assert arr.shape == (50, 2) and np.all(np.isfinite(arr))
        print("[PASS] test_classical_mode_preserved")


if __name__ == "__main__":
    test_triclinic_volume()
    test_cic_slice_invariance()
    test_circular_com_across_pbc()
    test_1d_2d_consistency_and_rectangular_grid()
    test_classical_mode_preserved()
    print("\nALL 5 CORE TESTS PASSED!")
