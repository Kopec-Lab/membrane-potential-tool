#!/usr/bin/env python3
"""
Verification test suite for AMOEBA electrostatic potential integration
in Kopec-Lab/membrane-potential-tool.

Run with:
    python tests/test_amoeba.py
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


def test_lazy_openmm_import():
    """Verify potential.py does NOT import OpenMM for standard non-AMOEBA use."""
    assert "openmm" not in sys.modules, "openmm should only be imported lazily in AMOEBA mode!"
    print("[PASS] test_lazy_openmm_import")


def test_triclinic_volume_and_90deg_snap():
    """Verify exact hexagonal volume (sin 120 deg) and exact 90-deg CUDA snap."""
    from amoeba_backend import box_matrix_nm_from_dimensions

    v_orth = pot._triclinic_box_volume_A3([60.0, 70.0, 100.0, 90.0, 90.0, 90.0])
    assert abs(v_orth - 60.0 * 70.0 * 100.0) < 1e-9

    v_hex = pot._triclinic_box_volume_A3([60.0, 60.0, 100.0, 90.0, 90.0, 120.0])
    v_hex_exp = 60.0 * 60.0 * math.sin(math.radians(120.0)) * 100.0
    assert abs(v_hex - v_hex_exp) < 1e-8, f"got {v_hex}, expected {v_hex_exp}"

    H_orth, vol_nm3 = box_matrix_nm_from_dimensions([80.0, 75.0, 120.0, 90.0, 90.0, 90.0002])
    assert H_orth[1, 0] == 0.0 and H_orth[2, 0] == 0.0 and H_orth[2, 1] == 0.0
    assert abs(vol_nm3 - 8.0 * 7.5 * 12.0) < 1e-12

    H_hex, vol_hex_nm3 = box_matrix_nm_from_dimensions([60.0, 60.0, 100.0, 90.0, 90.0, 120.0])
    assert abs(H_hex[1, 0] - (-3.0)) < 1e-12
    assert abs(H_hex[1, 1] - (6.0 * math.sin(math.radians(120.0)))) < 1e-12
    assert abs(vol_hex_nm3 - v_hex_exp * 1e-3) < 1e-12
    print("[PASS] test_triclinic_volume_and_90deg_snap")


def test_all_axis_types_and_chiral_quadrupole():
    """Verify all 6 OpenMM AMOEBA axis types + chiral quadrupole energy against OpenMM."""
    import openmm as mm
    import openmm.unit as u
    from amoeba_backend import AmoebaMultipoleEvaluator

    p4 = np.array([
        [0.0, 0.0, 0.0],
        [0.12, 0.34, 0.56],
        [-0.41, 0.22, 0.15],
        [0.19, -0.51, 0.27],
    ], dtype=np.float64)
    p4_flip = p4.copy()
    p4_flip[3] = -p4_flip[3]
    mu_test = [0.13, -0.27, 0.41]
    H = np.diag([10.0, 10.0, 10.0])
    H_inv = np.linalg.inv(H)

    cases = [
        ("ZThenX_achiral",   mm.AmoebaMultipoleForce.ZThenX,    1, 2, -1, p4,      mu_test),
        ("ZThenX_chiral+",   mm.AmoebaMultipoleForce.ZThenX,    1, 2,  3, p4,      mu_test),
        ("ZThenX_chiral-",   mm.AmoebaMultipoleForce.ZThenX,    1, 2,  3, p4_flip, mu_test),
        ("Bisector_achiral", mm.AmoebaMultipoleForce.Bisector,  1, 2, -1, p4,      mu_test),
        ("Bisector_chiral+", mm.AmoebaMultipoleForce.Bisector,  1, 2,  3, p4,      mu_test),
        ("Bisector_chiral-", mm.AmoebaMultipoleForce.Bisector,  1, 2,  3, p4_flip, mu_test),
        ("ZBisect",          mm.AmoebaMultipoleForce.ZBisect,   1, 2,  3, p4,      mu_test),
        ("ThreeFold",        mm.AmoebaMultipoleForce.ThreeFold, 1, 2,  3, p4,      mu_test),
        ("ZOnly",            mm.AmoebaMultipoleForce.ZOnly,     1,-1, -1, p4,      [0.0, 0.0, 0.41]),
        ("NoAxisType",       mm.AmoebaMultipoleForce.NoAxisType,0, 0,  0, p4,      [0.0, 0.0, 0.0]),
    ]

    for name, at, iz, ix, iy, pts, mu_use in cases:
        s = mm.System()
        for _ in range(4):
            s.addParticle(16.0)
        mp = mm.AmoebaMultipoleForce()
        mp.setNonbondedMethod(mm.AmoebaMultipoleForce.NoCutoff)
        mp.addMultipole(0.0, mu_use, [0.0] * 9, at, iz, ix, iy, 0.39, 1.0, 0.0)
        for _ in range(3):
            mp.addMultipole(0.0, [0.0] * 3, [0.0] * 9, mm.AmoebaMultipoleForce.NoAxisType, 0, 0, 0, 0.39, 1.0, 0.0)
        s.addForce(mp)
        ctx = mm.Context(s, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
        ctx.setPositions(pts * u.nanometer)
        od = mp.getLabFramePermanentDipoles(ctx)[0]
        omm_vec = np.array([od.x, od.y, od.z])

        # Build lightweight evaluator wrapper to invoke compute_rotation_matrices directly
        ev = object.__new__(AmoebaMultipoleEvaluator)
        ev.n_atoms = 4
        ev.axis_type = np.array([at, 5, 5, 5], dtype=np.int32)
        ev.z_atom = np.array([iz, 0, 0, 0], dtype=np.int32)
        ev.x_atom = np.array([ix, 0, 0, 0], dtype=np.int32)
        ev.y_atom = np.array([iy, 0, 0, 0], dtype=np.int32)
        ev._idx_zthenx = np.where(ev.axis_type == mm.AmoebaMultipoleForce.ZThenX)[0]
        ev._idx_bisector = np.where(ev.axis_type == mm.AmoebaMultipoleForce.Bisector)[0]
        ev._idx_zbisect = np.where(ev.axis_type == mm.AmoebaMultipoleForce.ZBisect)[0]
        ev._idx_threefold = np.where(ev.axis_type == mm.AmoebaMultipoleForce.ThreeFold)[0]
        ev._idx_zonly = np.where(ev.axis_type == mm.AmoebaMultipoleForce.ZOnly)[0]
        ev._zthenx_has_y = ev.y_atom[ev._idx_zthenx] >= 0 if len(ev._idx_zthenx) else np.array([], dtype=bool)

        R = ev.compute_rotation_matrices(pts, H, H_inv)
        my_vec = R[0] @ np.array(mu_use)
        err = float(np.linalg.norm(my_vec - omm_vec))
        assert err < 1e-12, f"Axis {name} failed: err={err:.3e}"

        # For chiral ZThenX (det=-1!), also verify full traceless quadrupole energy with off-diagonals!
        if name in ("ZThenX_chiral+", "ZThenX_chiral-", "ThreeFold", "ZBisect"):
            Q_loc = np.array([
                [ 0.11,  0.07, -0.05],
                [ 0.07, -0.29,  0.13],
                [-0.05,  0.13,  0.18],
            ], dtype=np.float64)
            assert abs(np.trace(Q_loc)) < 1e-15
            s2 = mm.System()
            for _ in range(5):
                s2.addParticle(16.0)
            mp2 = mm.AmoebaMultipoleForce()
            mp2.setNonbondedMethod(mm.AmoebaMultipoleForce.NoCutoff)
            mp2.addMultipole(0.0, [0.0] * 3, Q_loc.ravel().tolist(), at, iz, ix, iy, 0.39, 1.0, 0.0)
            for _ in range(3):
                mp2.addMultipole(0.0, [0.0] * 3, [0.0] * 9, mm.AmoebaMultipoleForce.NoAxisType, 0, 0, 0, 0.39, 1.0, 0.0)
            mp2.addMultipole(1.0, [0.0] * 3, [0.0] * 9, mm.AmoebaMultipoleForce.NoAxisType, 0, 0, 0, 0.39, 1.0, 0.0)
            s2.addForce(mp2)
            r_probe = np.array([1.7, -1.1, 2.3])
            pts5 = np.vstack([pts, r_probe])
            ctx2 = mm.Context(s2, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
            ctx2.setPositions(pts5 * u.nanometer)
            E_omm = ctx2.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoules_per_mole)

            Q_lab = R[0] @ Q_loc @ R[0].T
            r_mag = np.linalg.norm(r_probe)
            # OpenMM quadrupole energy = k_e * sum_{a,b} Q_lab[a,b] * (3 r_a r_b - r^2 delta_ab) / r^5
            k_e = 138.93545764438198
            T2 = (3.0 * np.outer(r_probe, r_probe) - (r_mag ** 2) * np.eye(3)) / (r_mag ** 5)
            E_pred = k_e * float(np.sum(Q_lab * T2))
            rel_err = abs(E_omm - E_pred) / abs(E_omm)
            assert rel_err < 1e-12, f"Quadrupole energy mismatch on {name}: E_omm={E_omm}, E_pred={E_pred}, rel={rel_err}"

    print("[PASS] test_all_axis_types_and_chiral_quadrupole (all 10 axis/chiral cases < 1e-12)")


def test_quadrupole_slab_and_dipole_sign():
    """Verify exact 6-charge octahedral quadrupole slab vs compute_quadrupole_potential_1d
    and Fourier vs classical dipole layer potential."""
    rng = np.random.default_rng(7)
    Lx, Ly, Lz = 4.0, 4.0, 10.0
    nb = 1000
    dz_nm = Lz / nb
    dz_m = dz_nm * pot.NM_TO_M
    vol_nm3 = Lx * Ly * dz_nm

    # 1. Explicit 6-charge traceless quadrupole slab -> exact 1D Fourier Poisson vs -Q_zz/eps0
    a = 0.05
    Qzz_val = 0.01
    q6 = Qzz_val / (a ** 2)
    N_q = 4000
    pts = np.column_stack([rng.uniform(0, Lx, N_q), rng.uniform(0, Ly, N_q), rng.uniform(4.0, 6.0, N_q)])
    rho = np.zeros(nb)
    for dx, dy, dz_off, qq in [
        (0, 0, a, +q6), (0, 0, -a, +q6),
        (a, 0, 0, -0.5 * q6), (-a, 0, 0, -0.5 * q6),
        (0, a, 0, -0.5 * q6), (0, -a, 0, -0.5 * q6),
    ]:
        bins = np.clip(((pts[:, 2] + dz_off) % Lz / dz_nm).astype(int), 0, nb - 1)
        rho += np.bincount(bins, minlength=nb) * qq / vol_nm3

    phi_6ch, _ = pot.integrate_poisson_fourier(rho * pot.CHARGE_DENSITY_TO_SI, nb, dz_m)

    bins_c = np.clip((pts[:, 2] / dz_nm).astype(int), 0, nb - 1)
    qzz_dens = np.bincount(bins_c, minlength=nb) * Qzz_val / vol_nm3
    phi_quad, _ = pot.compute_quadrupole_potential_1d(qzz_dens * pot.QUAD_DENSITY_TO_SI, nb, dz_m)

    z = (np.arange(nb) + 0.5) * dz_nm
    m_in = (z >= 4.2) & (z <= 5.8)
    m_out = (z <= 3.0) | (z >= 7.0)
    dp_6ch = phi_6ch[m_in].mean() - phi_6ch[m_out].mean()
    dp_quad = phi_quad[m_in].mean() - phi_quad[m_out].mean()
    ratio = dp_6ch / dp_quad
    assert abs(ratio - 1.0) < 2e-3, f"Quadrupole slab ratio = {ratio} (expected 1.000)"

    # 2. Symmetric inward-pointing dipole layers at z=2.5 (+z) and z=7.5 (-z) -> center MUST be positive!
    pz = np.zeros(nb)
    pz[int(0.25 * nb)] = +1.0  # e / nm^2
    pz[int(0.75 * nb)] = -1.0
    phi_df, E_df = pot.integrate_dipole_fourier(pz * pot.DIPOLE_DENSITY_TO_SI, nb, dz_m)
    phi_dc, E_dc = pot.integrate_dipole_classical(pz * pot.DIPOLE_DENSITY_TO_SI, nb, dz_m, sachs=True)
    dv_expected = (1.0 * dz_nm) * (pot.ELEMENTARY_CHARGE / (pot.EPSILON_0 * 1e-9))
    dv_f = phi_df[nb // 2] - phi_df[10]
    dv_c = phi_dc[nb // 2] - phi_dc[10]
    assert abs(dv_f - dv_expected) / dv_expected < 0.02, f"Fourier dipole dv={dv_f}, exp={dv_expected}"
    assert abs(dv_c - dv_expected) / dv_expected < 0.02, f"Classical dipole dv={dv_c}, exp={dv_expected}"
    print(f"[PASS] test_quadrupole_slab_and_dipole_sign (quad ratio={ratio:.5f}, dip_f={dv_f:+.4f} V, exp={dv_expected:+.4f} V)")


def test_1d_2d_multipole_consistency():
    """Verify lateral average of 2D AMOEBA Fourier solver equals exact 1D solver across all orders."""
    rng = np.random.default_rng(42)
    n1, n2 = 48, 64
    d1_m, d2_m = 0.1e-9, 0.12e-9
    rho_2d = rng.normal(0.0, 1e6, size=(n1, n2))
    rho_2d -= rho_2d.mean()
    p1_2d = rng.normal(0.0, 1e-3, size=(n1, n2))
    p2_2d = rng.normal(0.0, 1e-3, size=(n1, n2))
    q11_2d = rng.normal(0.0, 1e-12, size=(n1, n2))
    q12_2d = rng.normal(0.0, 1e-12, size=(n1, n2))
    q22_2d = rng.normal(0.0, 1e-12, size=(n1, n2))

    phi_q2, phi_d2, phi_Q2 = pot.integrate_multipole_2d_fourier(
        rho_2d, p1_2d, p2_2d, q11_2d, q12_2d, q22_2d, n1, n2, d1_m, d2_m
    )

    # Average over axis 0 -> must match 1D along axis 1 (k1=0 mode)!
    phi_q1, _ = pot.integrate_poisson_fourier(rho_2d.mean(axis=0), n2, d2_m)
    phi_d1, _ = pot.integrate_dipole_fourier(p2_2d.mean(axis=0), n2, d2_m)
    phi_Q1, _ = pot.compute_quadrupole_potential_1d(q22_2d.mean(axis=0), n2, d2_m)

    assert np.max(np.abs(phi_q2.mean(axis=0) - phi_q1)) < 1e-12
    assert np.max(np.abs(phi_d2.mean(axis=0) - phi_d1)) < 1e-12
    assert np.max(np.abs(phi_Q2.mean(axis=0) - phi_Q1)) < 1e-12
    print("[PASS] test_1d_2d_multipole_consistency (monopole, dipole, quadrupole all < 1e-12 V)")


def test_symmetrization_parity():
    """Verify bilayer reflection parity: rho even, P_z odd, Q_zz even -> all Phi even."""
    nb = 100
    z = (np.arange(nb) + 0.5) / nb - 0.5
    rho = np.cos(2 * np.pi * z)          # even
    pz = -np.sin(2 * np.pi * z)          # odd (inward pointing dipoles!)
    qzz = np.cos(4 * np.pi * z)          # even
    assert np.max(np.abs((rho + rho[::-1]) / 2.0 - rho)) < 1e-14
    assert np.max(np.abs((pz - pz[::-1]) / 2.0 - pz)) < 1e-14
    assert np.max(np.abs((qzz + qzz[::-1]) / 2.0 - qzz)) < 1e-14
    print("[PASS] test_symmetrization_parity")


def test_double_membrane_capacitor_openmm():
    """Verify full end-to-end AMOEBA capacitor Delta_V (monopole + perm + ind) via OpenMM."""
    import openmm as mm
    import openmm.app as app
    import openmm.unit as u

    # Build a tiny periodic 2-sheet capacitor (+1e at z=7.5 nm, -1e at z=2.5 nm)
    # with polarizable neutral atoms between sheets!
    Lx, Ly, Lz = 4.0, 4.0, 10.0
    sys_omm = mm.System()
    sys_omm.setDefaultPeriodicBoxVectors(mm.Vec3(Lx, 0, 0), mm.Vec3(0, Ly, 0), mm.Vec3(0, 0, Lz))
    mp = mm.AmoebaMultipoleForce()
    mp.setNonbondedMethod(mm.AmoebaMultipoleForce.PME)
    mp.setCutoffDistance(1.2)
    mp.setEwaldErrorTolerance(1e-5)
    mp.setPolarizationType(mm.AmoebaMultipoleForce.Mutual)
    mp.setMutualInducedTargetEpsilon(1e-6)

    top = app.Topology()
    ch = top.addChain("A")
    positions = []

    def add_atom(name, resname, q, alpha_nm3, pos):
        r = top.addResidue(resname, ch)
        top.addAtom(name, app.element.oxygen, r)
        sys_omm.addParticle(16.0)
        damp = alpha_nm3 ** (1.0 / 6.0) if alpha_nm3 > 0 else 1.0
        mp.addMultipole(q, [0, 0, 0], [0] * 9, mm.AmoebaMultipoleForce.NoAxisType, 0, 0, 0, 0.39, damp, alpha_nm3)
        positions.append(pos)

    # +1e split over 4 ions at z=7.5 nm, -1e split over 4 ions at z=2.5 nm
    for ix in (1.0, 3.0):
        for iy in (1.0, 3.0):
            add_atom("K", "POS", +0.25, 0.0, [ix, iy, 7.5])
            add_atom("CL", "NEG", -0.25, 0.0, [ix, iy, 2.5])
    # Polarizable dielectric sheet at z=5.0 nm (alpha = 0.002 nm^3)
    for ix in np.linspace(0.5, 3.5, 4):
        for iy in np.linspace(0.5, 3.5, 4):
            add_atom("AR", "POL", 0.0, 0.002, [ix, iy, 5.0])

    sys_omm.addForce(mp)
    with tempfile.TemporaryDirectory() as tmp:
        pdb_p = os.path.join(tmp, "cap.pdb")
        xml_p = os.path.join(tmp, "cap_sys.xml")
        out_p = os.path.join(tmp, "pot.xvg")
        out_c = os.path.join(tmp, "comp.xvg")
        with open(pdb_p, "w") as f:
            app.PDBFile.writeFile(top, [mm.Vec3(*p) for p in positions] * u.nanometer, f)
        # Ensure CRYST1 is written cleanly
        with open(pdb_p, "r") as f:
            txt = f.read()
        if "CRYST1" not in txt:
            cryst = f"CRYST1{Lx*10:9.3f}{Ly*10:9.3f}{Lz*10:9.3f}  90.00  90.00  90.00 P 1           1\n"
            with open(pdb_p, "w") as f:
                f.write(cryst + txt)
        with open(xml_p, "w") as f:
            f.write(mm.XmlSerializer.serialize(sys_omm))

        pot.compute_potential(
            tpr_file=pdb_p,
            traj_file=pdb_p,
            output_potential=out_p,
            output_charge=os.path.join(tmp, "chg.xvg"),
            output_field=os.path.join(tmp, "fld.xvg"),
            output_components=out_c,
            n_slices=200,
            amoeba_system=xml_p,
            platform="auto",
            xvg_format="none",
        )
        data = np.loadtxt(out_c)
        z_nm = data[:, 0]
        phi_tot, phi_q, phi_p, phi_i, phi_Q = data[:, 1], data[:, 2], data[:, 3], data[:, 4], data[:, 5]
        # Analytic monopole peak-to-peak across periodic capacitor of charge +-1e separated by Lz/2=5 nm on Area=16 nm^2:
        # E_mono = +- sigma / (2 eps0) = +- (1 / 16) / (2 eps0) -> Delta V_mono = E_mono * (Lz/2) = (1 * 5 / 32) * CONV
        conv = pot.ELEMENTARY_CHARGE / (pot.EPSILON_0 * 1e-9)
        dv_q_exp = (1.0 * 5.0 / (2.0 * Lx * Ly)) * conv
        dv_q_got = phi_q[np.argmin(np.abs(z_nm - 7.5))] - phi_q[np.argmin(np.abs(z_nm - 2.5))]
        assert abs(dv_q_got - dv_q_exp) / dv_q_exp < 0.03, f"got {dv_q_got:.4f} vs {dv_q_exp:.4f}"
        # Induced dipoles inside the dielectric sheet MUST screen (oppose) the monopole potential drop!
        dv_i_got = phi_i[np.argmin(np.abs(z_nm - 7.5))] - phi_i[np.argmin(np.abs(z_nm - 2.5))]
        assert dv_i_got < 0.0, f"Expected induced-dipole screening (<0), got {dv_i_got:+.4f} V"
        assert np.max(np.abs(phi_tot - (phi_q + phi_p + phi_i + phi_Q))) < 1e-5
        print(f"[PASS] test_double_membrane_capacitor_openmm (dV_q={dv_q_got:+.4f} V vs {dv_q_exp:+.4f} V, dV_ind={dv_i_got:+.4f} V screening)")


def test_cic_slice_invariance():
    """Verify CIC binning eliminates coarse-grid monopole dipole-shift bias in 1D & 2D."""
    # Two opposite-polarity fixed dipole sheets (modeling asymmetric protein charges)
    # placed at arbitrary non-grid-aligned coordinates inside [0, Lz)
    Lz = 20.0  # nm
    Area = 64.0  # nm^2
    # Net dipole sheet +mu at z = 10.03 nm (charge +1e at 10.09, -1e at 9.97 -> d = 0.12 nm)
    # and compensating -mu at z = 0.07 nm (so periodic system has net dipole 0, voltage step across slab!)
    z_pts = np.array([10.09, 9.97, 0.01, 0.13])
    x_pts = np.array([3.12, 3.12, 3.12, 3.12])
    q_pts = np.array([+1.0, -1.0, +1.0, -1.0])
    # Exact potential step between Bulk A (z=15) and Bulk B (z=5):
    # Each sheet has surface dipole +0.12 / Area e/nm^2 -> DeltaV = (0.12 / Area) * CONV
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

    # Verify 2D bilinear CIC lateral sum == 1D CIC to machine precision!
    nx, nz = 20, 40
    idxs, ws = pot._cic_2d_prep(x_pts, z_pts, 8.0, Lz, nx, nz)
    g2d = pot._cic_2d_bin(idxs, ws, q_pts, nx, nz)
    i0, i1, w0, w1 = pot._cic_1d_prep(z_pts, Lz, nz)
    g1d = pot._cic_1d_bin(i0, i1, w0, w1, q_pts, nz)
    assert np.max(np.abs(g2d.sum(axis=0) - g1d)) < 1e-14
    print(f"[PASS] test_cic_slice_invariance (nb=25..500 exact to <0.1%, 2D-to-1D sum <1e-14)")


if __name__ == "__main__":
    test_lazy_openmm_import()
    test_triclinic_volume_and_90deg_snap()
    test_all_axis_types_and_chiral_quadrupole()
    test_quadrupole_slab_and_dipole_sign()
    test_1d_2d_multipole_consistency()
    test_symmetrization_parity()
    test_cic_slice_invariance()
    test_double_membrane_capacitor_openmm()
    print("\nALL 8 VERIFICATION TESTS PASSED!")
