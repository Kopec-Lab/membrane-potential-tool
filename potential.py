#!/usr/bin/env python3
"""
Calculate electrostatic potential along a box axis from MD simulations.

Reimplements the functionality of GROMACS 'gmx potential' using MDAnalysis.
Computes charge density, electric field, and electrostatic potential by
slicing the system along a chosen axis and solving the Poisson equation.

By default, solves Poisson's equation in Fourier space, which naturally
respects periodic boundary conditions and avoids artifacts from molecule
splitting at the box boundary. Classical real-space double integration
(as in gmx potential) is available via -classical, with an optional
Sachs et al. correction (-sachs).

Reference: Gurtovenko & Vattulainen, J. Chem. Phys. 130, 215107 (2009).
"""

import argparse
import os
import sys
import time
import warnings
import numpy as np
import MDAnalysis as mda

# Physical constants
ELEMENTARY_CHARGE = 1.602176634e-19      # C
EPSILON_0 = 8.8541878128e-12             # C^2 / (N m^2)
NM_TO_M = 1e-9

# Conversion factors to SI
CHARGE_DENSITY_TO_SI = ELEMENTARY_CHARGE / (NM_TO_M ** 3)  # e/nm^3 -> C/m^3
DIPOLE_DENSITY_TO_SI = ELEMENTARY_CHARGE / (NM_TO_M ** 2)  # e/nm^2 -> C/m^2
QUAD_DENSITY_TO_SI = ELEMENTARY_CHARGE / NM_TO_M           # e/nm   -> C/m


def _triclinic_box_volume_A3(dimensions):
    """Exact unit-cell volume in A^3 from MDAnalysis dimensions [a,b,c,al,be,ga]."""
    a, b, c = float(dimensions[0]), float(dimensions[1]), float(dimensions[2])
    if len(dimensions) < 6 or dimensions[3] <= 0:
        return a * b * c
    al, be, ga = float(dimensions[3]), float(dimensions[4]), float(dimensions[5])
    if abs(al - 90.0) < 1e-3 and abs(be - 90.0) < 1e-3 and abs(ga - 90.0) < 1e-3:
        return a * b * c
    ca = 0.0 if abs(al - 90.0) < 1e-3 else np.cos(np.deg2rad(al))
    cb = 0.0 if abs(be - 90.0) < 1e-3 else np.cos(np.deg2rad(be))
    cg = 0.0 if abs(ga - 90.0) < 1e-3 else np.cos(np.deg2rad(ga))
    vol_sq = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg
    return a * b * c * float(np.sqrt(max(vol_sq, 1e-12)))


def _circular_com_1d(atom_group, ax_idx, box_length):
    """Mass-weighted circular center of mass along a periodic axis (in A).

    Avoids artificial jumps when a membrane or solute drifts across the
    periodic box boundary (0 / box_length). Falls back to uniform weights
    if topology masses are unavailable.
    """
    coords = atom_group.positions[:, ax_idx]
    try:
        weights = atom_group.masses
        if weights is None or np.sum(weights) <= 0.0:
            weights = np.ones(len(coords), dtype=np.float64)
    except Exception:
        weights = np.ones(len(coords), dtype=np.float64)
    theta = 2.0 * np.pi * (coords % box_length) / box_length
    c_val = float(np.sum(weights * np.cos(theta)))
    s_val = float(np.sum(weights * np.sin(theta)))
    if abs(c_val) < 1e-12 and abs(s_val) < 1e-12:
        return float(np.average(coords % box_length, weights=weights))
    ang = np.arctan2(s_val, c_val) % (2.0 * np.pi)
    return float(ang / (2.0 * np.pi) * box_length)


def _cic_1d_prep(positions, box_length, n_slices):
    """Precompute periodic Cloud-In-Cell (CIC) 1D linear assignment indices & weights.

    Distributes each atom linearly between the two nearest bin centers
    (k + 0.5) * dz under periodic wrapping. Conserves both total charge (0th
    moment) and dipole moment (1st moment) exactly at any slice width dz,
    eliminating coarse-grid monopole bias on centered asymmetric proteins/bilayers.
    """
    u = positions / (box_length / n_slices) - 0.5
    k0 = np.floor(u).astype(np.int64)
    f = u - k0
    i0 = k0 % n_slices
    i1 = (k0 + 1) % n_slices
    return i0, i1, 1.0 - f, f


def _cic_1d_bin(i0, i1, w0, w1, values, n_slices):
    return (
        np.bincount(i0, weights=values * w0, minlength=n_slices)
        + np.bincount(i1, weights=values * w1, minlength=n_slices)
    )


def _cic_2d_prep(pos1, pos2, box1, box2, n1, n2):
    """Precompute periodic 2D bilinear Cloud-In-Cell (CIC) indices & weights."""
    u1 = pos1 / (box1 / n1) - 0.5
    u2 = pos2 / (box2 / n2) - 0.5
    k1 = np.floor(u1).astype(np.int64)
    k2 = np.floor(u2).astype(np.int64)
    f1 = u1 - k1
    f2 = u2 - k2
    i1a = k1 % n1
    i1b = (k1 + 1) % n1
    i2a = k2 % n2
    i2b = (k2 + 1) % n2
    idx00 = i1a * n2 + i2a
    idx01 = i1a * n2 + i2b
    idx10 = i1b * n2 + i2a
    idx11 = i1b * n2 + i2b
    w00 = (1.0 - f1) * (1.0 - f2)
    w01 = (1.0 - f1) * f2
    w10 = f1 * (1.0 - f2)
    w11 = f1 * f2
    return (idx00, idx01, idx10, idx11), (w00, w01, w10, w11)


def _cic_2d_bin(idxs, ws, values, n1, n2):
    n_tot = n1 * n2
    out = np.bincount(idxs[0], weights=values * ws[0], minlength=n_tot)
    out += np.bincount(idxs[1], weights=values * ws[1], minlength=n_tot)
    out += np.bincount(idxs[2], weights=values * ws[2], minlength=n_tot)
    out += np.bincount(idxs[3], weights=values * ws[3], minlength=n_tot)
    return out.reshape(n1, n2)


def _load_universe_and_amoeba(tpr_file, traj_file, amoeba_ff=None,
                              amoeba_bonds=None, amoeba_system=None,
                              amoeba_polarization="mutual",
                              amoeba_cutoff=0.8, amoeba_ewald_tol=5e-4,
                              amoeba_mutual_eps=1e-5, include_induced=True,
                              platform="auto", require_gpu=False):
    """Load MDAnalysis Universe and (if AMOEBA mode) an AmoebaMultipoleEvaluator."""
    amoeba_mode = bool(amoeba_ff) or (amoeba_system is not None)
    if not amoeba_mode:
        print(f"Loading topology from {tpr_file}...")
        u = mda.Universe(tpr_file, traj_file)
        if not hasattr(u.atoms, "charges"):
            raise RuntimeError(
                "No charges found in the topology file. "
                "Ensure you are using a .tpr/.psf file with charges, or pass "
                "-amoeba-ff / -amoeba-system for AMOEBA trajectories."
            )
        return u, None

    # Lazy import so non-AMOEBA users never need OpenMM installed
    script_dir = os.path.dirname(os.path.abspath(__file__))
    if script_dir not in sys.path:
        sys.path.insert(0, script_dir)
    from amoeba_backend import AmoebaMultipoleEvaluator

    evaluator = AmoebaMultipoleEvaluator(
        struct_file=tpr_file,
        ff_xmls=amoeba_ff,
        bond_xmls=amoeba_bonds,
        system_xml=amoeba_system,
        polarization=amoeba_polarization,
        cutoff_nm=amoeba_cutoff,
        ewald_tol=amoeba_ewald_tol,
        mutual_eps=amoeba_mutual_eps,
        include_induced=include_induced,
        platform_name=platform,
        require_gpu=require_gpu,
    )
    print(f"Loading trajectory from {traj_file} using OpenMM topology ({tpr_file})...")
    u = mda.Universe(evaluator.topology, traj_file)
    if len(u.atoms) != evaluator.n_atoms:
        raise RuntimeError(
            f"Trajectory/topology atom count mismatch: MDAnalysis Universe has "
            f"{len(u.atoms)} atoms, AMOEBA evaluator has {evaluator.n_atoms}."
        )
    return u, evaluator


def parse_ndx(filename):
    """Parse a GROMACS index (.ndx) file.

    Returns an ordered list of (group_name, atom_indices) tuples.
    Atom indices are 0-based (converted from GROMACS 1-based).
    """
    groups = []
    current_name = None
    current_indices = []

    with open(filename) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(';'):
                continue
            if line.startswith('['):
                # Save previous group
                if current_name is not None:
                    groups.append((current_name, np.array(current_indices, dtype=int)))
                current_name = line.strip('[] ')
                current_indices = []
            else:
                # Parse atom indices (1-based in .ndx, convert to 0-based)
                current_indices.extend(int(x) - 1 for x in line.split())

    # Save last group
    if current_name is not None:
        groups.append((current_name, np.array(current_indices, dtype=int)))

    return groups


def generate_default_groups(universe):
    """Generate default index groups from the topology, similar to gmx make_ndx.

    Returns an ordered list of (group_name, atom_indices) tuples (0-based).
    """
    groups = []

    # System: all atoms
    groups.append(("System", np.arange(len(universe.atoms))))

    # Per-residue-name groups
    resnames = []
    seen = set()
    for res in universe.atoms.residues:
        if res.resname not in seen:
            resnames.append(res.resname)
            seen.add(res.resname)

    for rn in resnames:
        sel = universe.select_atoms(f"resname {rn}")
        groups.append((rn, sel.ix.copy()))

    return groups


def prompt_group_selection(groups, prompt_text):
    """Display available groups and prompt the user to select one.

    Returns the (group_name, atom_indices) tuple for the chosen group.
    """
    print(f"\n{prompt_text}")
    print("-" * 50)
    for i, (name, indices) in enumerate(groups):
        print(f"  {i:3d}  {name} ({len(indices)} atoms)")
    print("-" * 50)

    while True:
        try:
            choice = input(f"Select group (0-{len(groups)-1}): ").strip()
            idx = int(choice)
            if 0 <= idx < len(groups):
                name, indices = groups[idx]
                print(f"  -> Selected: {name} ({len(indices)} atoms)")
                return groups[idx]
            else:
                print(f"  Invalid choice. Enter a number between 0 and {len(groups)-1}.")
        except ValueError:
            print(f"  Invalid input. Enter a number.")
        except (EOFError, KeyboardInterrupt):
            print("\nAborted.")
            sys.exit(1)


def estimate_n_slices(box_length_nm, n_atoms):
    """Estimate a reasonable number of slices."""
    n_from_resolution = int(box_length_nm / 0.02)
    n_from_atoms = max(10, n_atoms // 5)
    n_slices = min(n_from_resolution, n_from_atoms)
    n_slices = max(50, min(1000, n_slices))
    return n_slices


def write_xvg(filename, x, datasets, title, xlabel, ylabel, legends,
              xvg_format="xmgrace"):
    """Write data in GROMACS .xvg format."""
    with open(filename, "w") as f:
        f.write(f"# This file was created by potential.py\n")
        f.write(f"# Electrostatic potential calculation using MDAnalysis\n")
        if xvg_format != "none":
            f.write(f'@    title "{title}"\n')
            f.write(f'@    xaxis  label "{xlabel}"\n')
            f.write(f'@    yaxis  label "{ylabel}"\n')
            f.write(f"@TYPE xy\n")
            for i, legend in enumerate(legends):
                f.write(f'@ s{i} legend "{legend}"\n')
        for i in range(len(x)):
            line = f"  {x[i]:.6f}"
            for ds in datasets:
                line += f"  {ds[i]:.6f}"
            f.write(line + "\n")


def integrate_poisson_fourier(charge_density_SI, n_slices, slice_width_m):
    """Solve Poisson equation in Fourier space (inherently periodic).

    Solves d^2 psi / dz^2 = -rho / epsilon_0 in reciprocal space:
        psi(k) = rho(k) / (k^2 * epsilon_0)   for k != 0

    The k=0 component (overall potential offset) is set to zero.
    """
    rho_fft = np.fft.rfft(charge_density_SI)
    k = 2 * np.pi * np.fft.rfftfreq(n_slices, d=slice_width_m)

    pot_fft = np.zeros_like(rho_fft)
    pot_fft[1:] = rho_fft[1:] / (k[1:]**2 * EPSILON_0)

    potential = np.fft.irfft(pot_fft, n=n_slices)

    E_fft = np.zeros_like(rho_fft)
    E_fft[1:] = -1j * k[1:] * pot_fft[1:]
    electric_field = np.fft.irfft(E_fft, n=n_slices)

    return potential, electric_field


def integrate_dipole_fourier(dipole_density_SI, n_slices, slice_width_m):
    """Solve 1D dipole potential in Fourier space (inherently periodic).

    Solves d psi_dip / dz = +(P_z - <P_z>) / epsilon_0 in reciprocal space:
        psi_dip(k) = -i * P_z(k) / (k * epsilon_0)   for k != 0
        E_dip(z)   = -d psi_dip / dz = -(P_z(z) - <P_z>) / epsilon_0
    """
    p_fft = np.fft.rfft(dipole_density_SI)
    k = 2 * np.pi * np.fft.rfftfreq(n_slices, d=slice_width_m)

    pot_fft = np.zeros_like(p_fft)
    pot_fft[1:] = -1j * p_fft[1:] / (k[1:] * EPSILON_0)
    potential = np.fft.irfft(pot_fft, n=n_slices)

    E_fft = np.zeros_like(p_fft)
    E_fft[1:] = -1j * k[1:] * pot_fft[1:]
    electric_field = np.fft.irfft(E_fft, n=n_slices)

    return potential, electric_field


def integrate_dipole_classical(dipole_density_SI, n_slices, slice_width_m,
                               sachs=False, correct=False):
    """Solve 1D dipole potential by real-space trapezoidal integration.

    Computes E_dip(z) = -(P_z(z) - <P_z>) / epsilon_0 and integrates
    psi_dip(z) = -integral E_dip dz with psi_dip(0) = 0.
    """
    pz = dipole_density_SI - dipole_density_SI.mean()
    electric_field = -pz / EPSILON_0

    potential = np.zeros(n_slices, dtype=np.float64)
    for i in range(1, n_slices):
        potential[i] = potential[i - 1] - (
            (electric_field[i - 1] + electric_field[i]) / 2.0
            * slice_width_m
        )

    if sachs or correct:
        z_frac = (np.arange(n_slices) + 0.5) / n_slices
        potential = potential - z_frac * potential[-1]

    return potential, electric_field


def compute_quadrupole_potential_1d(quad_density_SI, n_slices, slice_width_m,
                                    classical=False):
    """Compute local 1D quadrupole potential and electric field.

    Under OpenMM's traceless quadrupole convention (see AMOEBA_THEORY.md):
        psi_quad(z) = -(Q_zz(z) - <Q_zz>) / epsilon_0
        E_quad(z)   = -d psi_quad / dz = +(1 / epsilon_0) * dQ_zz / dz
    """
    q_zero = quad_density_SI - quad_density_SI.mean()
    potential = -q_zero / EPSILON_0
    if classical:
        electric_field = -np.gradient(potential, slice_width_m)
    else:
        pot_fft = np.fft.rfft(potential)
        k = 2 * np.pi * np.fft.rfftfreq(n_slices, d=slice_width_m)
        E_fft = -1j * k * pot_fft
        electric_field = np.fft.irfft(E_fft, n=n_slices)
    return potential, electric_field


def integrate_poisson_classical(charge_density_SI, n_slices, slice_width_m,
                                sachs=False, correct=False):
    """Solve Poisson equation by real-space double integration.

    Classical approach as in gmx potential. Uses the gmx potential sign
    convention: psi = +(1/epsilon_0) * double_integral(rho).

    Boundary conditions: psi(0) = 0, E(0) = 0.

    If correct=True, applies the gmx potential -correct procedure:
    subtract the mean charge density before integration, then subtract
    the mean electric field after the first integration. This removes
    both constant and linear drift terms from the potential.

    If sachs=True, applies the Sachs et al. correction instead.
    """
    rho = charge_density_SI.copy()

    if correct:
        # Step 1: subtract mean charge density (removes constant E drift)
        nonzero = np.abs(rho) > np.finfo(float).tiny
        if nonzero.any():
            rho[nonzero] -= rho[nonzero].mean()

    electric_field = np.zeros(n_slices, dtype=np.float64)
    for i in range(1, n_slices):
        electric_field[i] = electric_field[i - 1] + (
            (rho[i - 1] + rho[i]) / 2.0
            * slice_width_m / EPSILON_0
        )

    if correct:
        # Step 2: subtract mean electric field (removes linear psi drift)
        nonzero_E = np.abs(charge_density_SI) > np.finfo(float).tiny
        if nonzero_E.any():
            electric_field[nonzero_E] -= electric_field[nonzero_E].mean()

    potential = np.zeros(n_slices, dtype=np.float64)
    for i in range(1, n_slices):
        potential[i] = potential[i - 1] - (
            (electric_field[i - 1] + electric_field[i]) / 2.0
            * slice_width_m
        )

    if sachs:
        z_frac = (np.arange(n_slices) + 0.5) / n_slices
        potential = potential - z_frac * potential[-1]

    return potential, electric_field


def detect_water_regions(water_density, z_nm, threshold_frac=0.5):
    """Detect bulk water regions from water density profile.

    Returns a boolean mask over slices where water density exceeds
    threshold_frac * max(water_density). Contiguous regions shorter
    than 5 slices are discarded.
    """
    if water_density is None or water_density.max() == 0:
        return None
    threshold = threshold_frac * water_density.max()
    mask = water_density > threshold

    # Remove short contiguous regions (likely not bulk water)
    labeled = np.zeros_like(mask, dtype=int)
    label = 0
    for i in range(len(mask)):
        if mask[i]:
            if i == 0 or not mask[i - 1]:
                label += 1
            labeled[i] = label

    for lbl in range(1, label + 1):
        region = labeled == lbl
        if region.sum() < 5:
            mask[region] = False

    return mask


def find_contiguous_regions(mask, z_nm):
    """Find contiguous True regions in a boolean mask.

    Returns list of (start_idx, end_idx) tuples.
    """
    regions = []
    in_region = False
    for i in range(len(mask)):
        if mask[i] and not in_region:
            start = i
            in_region = True
        elif not mask[i] and in_region:
            regions.append((start, i - 1))
            in_region = False
    if in_region:
        regions.append((start, len(mask) - 1))
    return regions


def measure_water_slope(potential, z_nm, water_mask):
    """Measure the slope of the potential in bulk water regions.

    Fits each contiguous water region separately and returns the
    average slope, since different regions may be at different
    absolute potential levels (the reaction potential is periodic).

    Returns (slope_V_per_nm, slopes_per_region, r_squared_per_region).
    """
    if water_mask is None or water_mask.sum() < 3:
        return None, None, None

    regions = find_contiguous_regions(water_mask, z_nm)
    if not regions:
        return None, None, None

    slopes = []
    r_squareds = []
    for start, end in regions:
        if end - start < 2:
            continue
        z_reg = z_nm[start:end + 1]
        pot_reg = potential[start:end + 1]
        coeffs = np.polyfit(z_reg, pot_reg, 1)
        slopes.append(coeffs[0])

        pred = np.polyval(coeffs, z_reg)
        ss_res = np.sum((pot_reg - pred) ** 2)
        ss_tot = np.sum((pot_reg - pot_reg.mean()) ** 2)
        r_squareds.append(1 - ss_res / ss_tot if ss_tot > 0 else 0.0)

    if not slopes:
        return None, None, None

    avg_slope = np.mean(slopes)
    return avg_slope, slopes, r_squareds


def integrate_poisson_2d_fourier(charge_density_2d_SI, n1, n2, d1_m, d2_m):
    """Solve 2D Poisson equation in Fourier space.

    Solves d^2 psi/dx1^2 + d^2 psi/dx2^2 = -rho / epsilon_0
    in reciprocal space:
        psi(k1,k2) = rho(k1,k2) / ((k1^2 + k2^2) * epsilon_0)
    for (k1,k2) != (0,0).
    """
    rho_fft = np.fft.rfft2(charge_density_2d_SI)

    k1 = 2 * np.pi * np.fft.fftfreq(n1, d=d1_m)
    k2 = 2 * np.pi * np.fft.rfftfreq(n2, d=d2_m)

    K1, K2 = np.meshgrid(k1, k2, indexing='ij')
    k_sq = K1**2 + K2**2

    pot_fft = np.zeros_like(rho_fft)
    nonzero = k_sq > 0
    pot_fft[nonzero] = rho_fft[nonzero] / (k_sq[nonzero] * EPSILON_0)

    potential = np.fft.irfft2(pot_fft, s=(n1, n2))
    return potential


def integrate_multipole_2d_fourier(rho_SI, p1_SI, p2_SI, q11_SI, q12_SI, q22_SI,
                                   n1, n2, d1_m, d2_m):
    """Solve 2D multipole Poisson equation in Fourier space for individual orders.

    In reciprocal space:
        phi_q(k)    =  rho(k) / (k^2 * eps0)
        phi_dip(k)  = -i * (k1 * P1(k) + k2 * P2(k)) / (k^2 * eps0)
        phi_quad(k) = -(k1^2 * Q11(k) + 2*k1*k2 * Q12(k) + k2^2 * Q22(k)) / (k^2 * eps0)

    Returns (phi_q, phi_dip, phi_quad) in Volts, each shape (n1, n2).
    """
    k1 = 2 * np.pi * np.fft.fftfreq(n1, d=d1_m)
    k2 = 2 * np.pi * np.fft.rfftfreq(n2, d=d2_m)
    K1, K2 = np.meshgrid(k1, k2, indexing='ij')
    k_sq = K1**2 + K2**2
    nz = k_sq > 0

    def _inv(spec):
        out = np.zeros_like(spec)
        out[nz] = spec[nz] / (k_sq[nz] * EPSILON_0)
        return np.fft.irfft2(out, s=(n1, n2))

    phi_q = _inv(np.fft.rfft2(rho_SI)) if rho_SI is not None else np.zeros((n1, n2))
    if p1_SI is not None and p2_SI is not None:
        dip_num = -1j * (K1 * np.fft.rfft2(p1_SI) + K2 * np.fft.rfft2(p2_SI))
        phi_dip = _inv(dip_num)
    else:
        phi_dip = np.zeros((n1, n2))

    if q11_SI is not None and q12_SI is not None and q22_SI is not None:
        quad_num = -(
            (K1**2) * np.fft.rfft2(q11_SI)
            + 2.0 * K1 * K2 * np.fft.rfft2(q12_SI)
            + (K2**2) * np.fft.rfft2(q22_SI)
        )
        phi_quad = _inv(quad_num)
    else:
        phi_quad = np.zeros((n1, n2))

    return phi_q, phi_dip, phi_quad


def write_2d_map(filename, x1, x2, data, title, label1, label2, zlabel):
    """Write 2D data in gnuplot-compatible format.

    Format: three columns (axis1, axis2, value) with blank lines
    between rows (gnuplot pm3d / splot format). Also readable by
    numpy.loadtxt after stripping blanks.
    """
    with open(filename, "w") as f:
        f.write(f"# {title}\n")
        f.write(f"# Columns: {label1}  {label2}  {zlabel}\n")
        f.write(f"# Grid: {len(x1)} x {len(x2)}\n")
        for i in range(len(x1)):
            for j in range(len(x2)):
                f.write(f"  {x1[i]:.6f}  {x2[j]:.6f}  {data[i, j]:.6e}\n")
            f.write("\n")


def estimate_n_bins_2d(box_length_nm, n_atoms):
    """Estimate number of bins per axis for 2D maps.

    More conservative than 1D since each bin gets fewer atoms
    (n_atoms / n_bins^2 instead of n_atoms / n_bins).
    """
    n_from_resolution = int(box_length_nm / 0.05)
    n_from_atoms = max(10, int(np.sqrt(n_atoms / 5)))
    n_bins = min(n_from_resolution, n_from_atoms)
    n_bins = max(20, min(500, n_bins))
    return n_bins


def compute_potential_2d(tpr_file, traj_file, plane="XZ",
                         output_potential="potential_2d.dat",
                         output_charge="charge_2d.dat",
                         output_total="potential_total_2d.dat",
                         output_components=None,
                         n_slices=None, begin=None, end=None, dt=None,
                         stride=1, center=False, group=None, center_group=None,
                         ndx_file=None, efield=None, xvg_format="xmgrace",
                         amoeba_ff=None, amoeba_bonds=None, amoeba_system=None,
                         amoeba_polarization="mutual", amoeba_cutoff=0.8,
                         amoeba_ewald_tol=5e-4, amoeba_mutual_eps=1e-5,
                         include_quadrupole=True, include_induced=True,
                         platform="auto", require_gpu=False):
    """
    Compute 2D electrostatic potential map from MD trajectory.

    Bins charges (and for AMOEBA: permanent/induced dipoles and traceless
    quadrupoles) into a 2D grid on the specified plane, averages over the
    third axis, and solves the 2D Poisson equation in Fourier space.
    """
    axis_map = {"X": 0, "Y": 1, "Z": 2}
    plane = plane.upper()
    if len(plane) != 2 or plane[0] not in axis_map or plane[1] not in axis_map:
        raise ValueError(f"Invalid plane '{plane}'. Must be two of X, Y, Z "
                         f"(e.g., XZ, XY, YZ).")
    if plane[0] == plane[1]:
        raise ValueError(f"Plane axes must be different, got '{plane}'.")

    ax1_idx = axis_map[plane[0]]
    ax2_idx = axis_map[plane[1]]
    avg_axes = [i for i in range(3) if i not in (ax1_idx, ax2_idx)]
    avg_ax_idx = avg_axes[0]
    avg_ax_name = {0: "X", 1: "Y", 2: "Z"}[avg_ax_idx]

    print(f"2D potential map on {plane[0]}{plane[1]} plane "
          f"(averaging over {avg_ax_name})")

    # Load universe (and AMOEBA multipole evaluator if requested)
    u, amoeba_eval = _load_universe_and_amoeba(
        tpr_file, traj_file,
        amoeba_ff=amoeba_ff, amoeba_bonds=amoeba_bonds,
        amoeba_system=amoeba_system, amoeba_polarization=amoeba_polarization,
        amoeba_cutoff=amoeba_cutoff, amoeba_ewald_tol=amoeba_ewald_tol,
        amoeba_mutual_eps=amoeba_mutual_eps, include_induced=include_induced,
        platform=platform, require_gpu=require_gpu,
    )
    amoeba_mode = amoeba_eval is not None

    # --- Group selection ---
    if ndx_file is not None:
        groups = parse_ndx(ndx_file)
        if not groups:
            raise RuntimeError(f"No groups found in {ndx_file}")
        calc_name, calc_indices = prompt_group_selection(
            groups, "Select group for potential calculation:")
        atoms = u.atoms[calc_indices]
        if center:
            center_name, center_indices = prompt_group_selection(
                groups, "Select group for centering:")
            center_atoms = u.atoms[center_indices]
        else:
            center_atoms = atoms
    else:
        if group is None:
            group = "all"
        atoms = u.select_atoms(group)
        if center_group is None:
            center_atoms = atoms
        else:
            center_atoms = u.select_atoms(center_group)

    print(f"Selected {len(atoms)} atoms for analysis.")
    if len(atoms) == 0:
        raise RuntimeError(f"Atom selection '{group}' matched 0 atoms.")
    if center:
        print(f"Centering group: {len(center_atoms)} atoms.")
        if len(center_atoms) == 0:
            raise RuntimeError(
                f"Centering selection '{center_group}' matched 0 atoms. "
                "(Hint: for OpenMM .pdb/.cif topologies, use 'chainID ...' instead of 'segid ...'.)"
            )

    atom_ix = atoms.indices
    charges = amoeba_eval.charges[atom_ix] if amoeba_mode else atoms.charges

    # Estimate grid size
    u.trajectory[0]
    dims0 = u.dimensions
    box = dims0[:3]
    box1_nm = box[ax1_idx] / 10.0
    box2_nm = box[ax2_idx] / 10.0

    if len(dims0) >= 6 and any(abs(float(a) - 90.0) > 0.1 for a in dims0[3:6] if a > 0):
        warnings.warn(
            f"Non-orthorhombic unit cell detected (angles={dims0[3:6]}). "
            "2D Cartesian binning uses exact triclinic bin volume V_box/(n1*n2), "
            "but periodic wrapping along sheared in-plane axes is approximate.",
            RuntimeWarning,
        )

    if n_slices is None:
        n1 = estimate_n_bins_2d(box1_nm, len(atoms))
        n2 = estimate_n_bins_2d(box2_nm, len(atoms))
        print(f"Auto-selected {n1} x {n2} bins "
              f"(box: {box1_nm:.2f} x {box2_nm:.2f} nm).")
    elif isinstance(n_slices, (tuple, list)):
        if len(n_slices) == 1:
            n1 = n2 = int(n_slices[0])
        elif len(n_slices) == 2:
            n1, n2 = int(n_slices[0]), int(n_slices[1])
        else:
            raise ValueError(f"-sl expects 1 or 2 integers in 2D mode, got {n_slices}.")
        print(f"Using {n1} x {n2} bins.")
    else:
        n1 = int(n_slices)
        n2 = int(n_slices)
        print(f"Using {n1} x {n2} bins.")

    print("Integration method: 2D Fourier + CIC binning"
          + (" (AMOEBA multipoles)" if amoeba_mode else ""))

    if efield is not None:
        e1 = efield[ax1_idx]
        e2 = efield[ax2_idx]
        e_avg = efield[avg_ax_idx]
        print(f"Applied electric field: E = [{efield[0]}, {efield[1]}, {efield[2]}] V/nm")
        print(f"  In-plane components: E_{plane[0]} = {e1} V/nm, "
              f"E_{plane[1]} = {e2} V/nm")
        if e_avg != 0:
            print(f"  Note: E_{avg_ax_name} = {e_avg} V/nm component is along "
                  f"the averaging axis and does not appear in the 2D map.")

    # Accumulate densities over frames (charge in e/nm^3, dipole in e/nm^2, quad in e/nm)
    charge_density_sum = np.zeros((n1, n2), dtype=np.float64)
    if amoeba_mode:
        dp1_sum = np.zeros((n1, n2), dtype=np.float64)
        dp2_sum = np.zeros((n1, n2), dtype=np.float64)
        di1_sum = np.zeros((n1, n2), dtype=np.float64)
        di2_sum = np.zeros((n1, n2), dtype=np.float64)
        q11_sum = np.zeros((n1, n2), dtype=np.float64)
        q12_sum = np.zeros((n1, n2), dtype=np.float64)
        q22_sum = np.zeros((n1, n2), dtype=np.float64)

    n_frames = 0
    box1_sum = 0.0
    box2_sum = 0.0
    stride = max(1, int(stride))
    n_total_est = len(range(0, len(u.trajectory), stride))
    t_start = time.time()

    print("Processing trajectory...", flush=True)
    for ts in u.trajectory[::stride]:
        t = ts.time
        if begin is not None and t < begin:
            continue
        if end is not None and t > end:
            break
        if dt is not None and n_frames > 0:
            if abs(t % dt) > 0.01 and abs(t % dt - dt) > 0.01:
                continue

        t_f0 = time.time()
        box = ts.dimensions[:3]
        box1 = box[ax1_idx]
        box2 = box[ax2_idx]

        pos1 = atoms.positions[:, ax1_idx]
        pos2 = atoms.positions[:, ax2_idx]

        if center:
            com1 = _circular_com_1d(center_atoms, ax1_idx, box1)
            com2 = _circular_com_1d(center_atoms, ax2_idx, box2)
            pos1 = pos1 - com1 + box1 / 2.0
            pos2 = pos2 - com2 + box2 / 2.0

        pos1 = pos1 % box1
        pos2 = pos2 % box2

        # Periodic bilinear Cloud-In-Cell (CIC) assignment conserves exact dipoles at any grid spacing
        cic_idxs, cic_ws = _cic_2d_prep(pos1, pos2, box1, box2, n1, n2)

        # Exact bin volume in nm^3 (handles both orthorhombic and triclinic boxes)
        bin_vol_nm3 = _triclinic_box_volume_A3(ts.dimensions) * 1e-3 / (n1 * n2)

        if amoeba_mode:
            pos_all_nm = u.atoms.positions.astype(np.float64) / 10.0
            mp = amoeba_eval.evaluate_2d(
                pos_all_nm, ts.dimensions, ax1_idx, ax2_idx,
                include_quadrupole=include_quadrupole,
            )
            charge_density_sum += _cic_2d_bin(cic_idxs, cic_ws, mp["q"][atom_ix], n1, n2) / bin_vol_nm3
            dp1_sum += _cic_2d_bin(cic_idxs, cic_ws, mp["dip_perm_1"][atom_ix], n1, n2) / bin_vol_nm3
            dp2_sum += _cic_2d_bin(cic_idxs, cic_ws, mp["dip_perm_2"][atom_ix], n1, n2) / bin_vol_nm3
            di1_sum += _cic_2d_bin(cic_idxs, cic_ws, mp["dip_ind_1"][atom_ix], n1, n2) / bin_vol_nm3
            di2_sum += _cic_2d_bin(cic_idxs, cic_ws, mp["dip_ind_2"][atom_ix], n1, n2) / bin_vol_nm3
            if include_quadrupole and amoeba_eval.has_quadrupoles:
                q11_sum += _cic_2d_bin(cic_idxs, cic_ws, mp["quad_11"][atom_ix], n1, n2) / bin_vol_nm3
                q12_sum += _cic_2d_bin(cic_idxs, cic_ws, mp["quad_12"][atom_ix], n1, n2) / bin_vol_nm3
                q22_sum += _cic_2d_bin(cic_idxs, cic_ws, mp["quad_22"][atom_ix], n1, n2) / bin_vol_nm3
        else:
            charge_density_sum += _cic_2d_bin(cic_idxs, cic_ws, charges, n1, n2) / bin_vol_nm3

        box1_sum += box1
        box2_sum += box2
        n_frames += 1

        if amoeba_mode and n_frames == 2 and n_total_est > 2:
            dt_f = time.time() - t_f0
            eta_s = dt_f * max(0, n_total_est - 2)
            print(
                f"  [AMOEBA/{amoeba_eval.platform_name}] {dt_f*1000:.1f} ms/frame "
                f"(~{eta_s:.1f} s remaining for {n_total_est - 2} frames)",
                flush=True,
            )
        elif amoeba_mode and n_frames % 50 == 0:
            elapsed = time.time() - t_start
            print(
                f"  [AMOEBA/{amoeba_eval.platform_name}] {n_frames}/{n_total_est} frames "
                f"({elapsed/n_frames*1000:.1f} ms/frame)",
                flush=True,
            )

    if n_frames == 0:
        raise RuntimeError("No frames were processed. Check -b/-e/-dt/-stride options.")

    elapsed = time.time() - t_start
    print(f"Processed {n_frames} frames in {elapsed:.2f} s.")

    charge_density_e_nm3 = charge_density_sum / n_frames
    charge_density_SI = charge_density_e_nm3 * CHARGE_DENSITY_TO_SI

    avg_box1_nm = (box1_sum / n_frames) / 10.0
    avg_box2_nm = (box2_sum / n_frames) / 10.0
    d1_nm = avg_box1_nm / n1
    d2_nm = avg_box2_nm / n2
    d1_m = d1_nm * NM_TO_M
    d2_m = d2_nm * NM_TO_M

    x1_nm = (np.arange(n1) + 0.5) * d1_nm
    x2_nm = (np.arange(n2) + 0.5) * d2_nm

    # Solve 2D Poisson
    if amoeba_mode:
        phi_q, phi_perm, phi_quad = integrate_multipole_2d_fourier(
            charge_density_SI,
            (dp1_sum / n_frames) * DIPOLE_DENSITY_TO_SI,
            (dp2_sum / n_frames) * DIPOLE_DENSITY_TO_SI,
            (q11_sum / n_frames) * QUAD_DENSITY_TO_SI if include_quadrupole else None,
            (q12_sum / n_frames) * QUAD_DENSITY_TO_SI if include_quadrupole else None,
            (q22_sum / n_frames) * QUAD_DENSITY_TO_SI if include_quadrupole else None,
            n1, n2, d1_m, d2_m,
        )
        _, phi_ind, _ = integrate_multipole_2d_fourier(
            None,
            (di1_sum / n_frames) * DIPOLE_DENSITY_TO_SI,
            (di2_sum / n_frames) * DIPOLE_DENSITY_TO_SI,
            None, None, None,
            n1, n2, d1_m, d2_m,
        )
        potential = phi_q + phi_perm + phi_ind + phi_quad
    else:
        potential = integrate_poisson_2d_fourier(
            charge_density_SI, n1, n2, d1_m, d2_m)

    # Write outputs
    write_2d_map(output_charge, x1_nm, x2_nm, charge_density_e_nm3,
                 f"2D charge density on {plane[0]}{plane[1]} plane",
                 f"{plane[0]} (nm)", f"{plane[1]} (nm)",
                 "Charge density (e/nm^3)")
    print(f"Wrote 2D charge density to {output_charge}")

    write_2d_map(output_potential, x1_nm, x2_nm, potential,
                 f"2D electrostatic potential on {plane[0]}{plane[1]} plane"
                 + (" (AMOEBA total)" if amoeba_mode else ""),
                 f"{plane[0]} (nm)", f"{plane[1]} (nm)",
                 "Potential (V)")
    print(f"Wrote 2D potential to {output_potential}")

    if amoeba_mode and output_components is not None:
        stem = os.path.splitext(output_components)[0]
        for suffix, title_tag, arr in [
            ("monopole", "monopole", phi_q),
            ("perm_dipole", "permanent dipole", phi_perm),
            ("ind_dipole", "induced dipole", phi_ind),
            ("quadrupole", "quadrupole", phi_quad),
        ]:
            cname = f"{stem}_{suffix}.dat"
            write_2d_map(cname, x1_nm, x2_nm, arr,
                         f"2D AMOEBA {title_tag} potential on {plane[0]}{plane[1]} plane",
                         f"{plane[0]} (nm)", f"{plane[1]} (nm)", "Potential (V)")
            print(f"Wrote 2D {title_tag} potential to {cname}")

    # --- Applied electric field: total potential ---
    if efield is not None:
        e1 = efield[ax1_idx]
        e2 = efield[ax2_idx]

        X1, X2 = np.meshgrid(x1_nm, x2_nm, indexing='ij')
        total_potential = potential - e1 * X1 - e2 * X2

        write_2d_map(output_total, x1_nm, x2_nm, total_potential,
                     f"2D total potential (reaction + applied field) "
                     f"on {plane[0]}{plane[1]} plane",
                     f"{plane[0]} (nm)", f"{plane[1]} (nm)",
                     "Potential (V)")
        print(f"Wrote 2D total potential to {output_total}")

        print(f"\n--- Applied electric field analysis ---")
        print(f"Applied field: E = [{efield[0]}, {efield[1]}, {efield[2]}] V/nm")
        if e1 != 0:
            v1 = e1 * avg_box1_nm
            print(f"Voltage along {plane[0]}: E_{plane[0]} * L_{plane[0]} = "
                  f"{v1*1000:.1f} mV")
        if e2 != 0:
            v2 = e2 * avg_box2_nm
            print(f"Voltage along {plane[1]}: E_{plane[1]} * L_{plane[1]} = "
                  f"{v2*1000:.1f} mV")
        print(f"Total potential range: [{total_potential.min():.4f}, "
              f"{total_potential.max():.4f}] V")

    # Summary
    print(f"\n--- 2D Map Summary ---")
    print(f"Plane: {plane[0]}{plane[1]} (averaged over {avg_ax_name})")
    print(f"Box dimensions: {avg_box1_nm:.3f} x {avg_box2_nm:.3f} nm")
    print(f"Grid: {n1} x {n2} bins")
    print(f"Bin size: {d1_nm:.4f} x {d2_nm:.4f} nm")
    print(f"Frames analyzed: {n_frames}")
    print(f"Potential range: [{potential.min():.4f}, {potential.max():.4f}] V")
    if amoeba_mode:
        print(f"  Monopole range:         [{phi_q.min():.4f}, {phi_q.max():.4f}] V")
        print(f"  Permanent dipole range: [{phi_perm.min():.4f}, {phi_perm.max():.4f}] V")
        print(f"  Induced dipole range:   [{phi_ind.min():.4f}, {phi_ind.max():.4f}] V")
        print(f"  Quadrupole range:       [{phi_quad.min():.4f}, {phi_quad.max():.4f}] V")
    print(f"Charge density range: [{charge_density_e_nm3.min():.4f}, "
          f"{charge_density_e_nm3.max():.4f}] e/nm^3")


def compute_potential(tpr_file, traj_file, output_potential="potential.xvg",
                      output_charge="charge.xvg", output_field="field.xvg",
                      output_total="potential_total.xvg",
                      output_components="potential_components.xvg",
                      axis="Z", n_slices=None, begin=None, end=None, dt=None,
                      stride=1, center=False, symmetrize=False, group=None,
                      center_group=None, ndx_file=None, classical=False,
                      sachs=False, correct=False, efield=None,
                      xvg_format="xmgrace",
                      amoeba_ff=None, amoeba_bonds=None, amoeba_system=None,
                      amoeba_polarization="mutual", amoeba_cutoff=0.8,
                      amoeba_ewald_tol=5e-4, amoeba_mutual_eps=1e-5,
                      include_quadrupole=True, include_induced=True,
                      platform="auto", require_gpu=False):
    """
    Compute 1D electrostatic potential from MD trajectory (GROMACS, CHARMM/Drude, or AMOEBA).
    """
    axis_map = {"X": 0, "Y": 1, "Z": 2}
    if axis.upper() not in axis_map:
        raise ValueError(f"Invalid axis '{axis}'. Must be X, Y, or Z.")
    ax_idx = axis_map[axis.upper()]

    if symmetrize:
        center = True

    # Load universe (and AMOEBA multipole evaluator if requested)
    u, amoeba_eval = _load_universe_and_amoeba(
        tpr_file, traj_file,
        amoeba_ff=amoeba_ff, amoeba_bonds=amoeba_bonds,
        amoeba_system=amoeba_system, amoeba_polarization=amoeba_polarization,
        amoeba_cutoff=amoeba_cutoff, amoeba_ewald_tol=amoeba_ewald_tol,
        amoeba_mutual_eps=amoeba_mutual_eps, include_induced=include_induced,
        platform=platform, require_gpu=require_gpu,
    )
    amoeba_mode = amoeba_eval is not None

    # --- Group selection ---
    if ndx_file is not None:
        groups = parse_ndx(ndx_file)
        if not groups:
            raise RuntimeError(f"No groups found in {ndx_file}")

        calc_name, calc_indices = prompt_group_selection(
            groups, "Select group for potential calculation:")
        atoms = u.atoms[calc_indices]

        if center or symmetrize:
            center_name, center_indices = prompt_group_selection(
                groups, "Select group for centering:")
            center_atoms = u.atoms[center_indices]
        else:
            center_atoms = atoms
    else:
        if group is None:
            group = "all"
        atoms = u.select_atoms(group)

        if center_group is None:
            center_atoms = atoms
        else:
            center_atoms = u.select_atoms(center_group)

    print(f"Selected {len(atoms)} atoms for analysis.")
    if len(atoms) == 0:
        raise RuntimeError(f"Atom selection '{group}' matched 0 atoms.")
    if center or symmetrize:
        print(f"Centering group: {len(center_atoms)} atoms.")
        if len(center_atoms) == 0:
            raise RuntimeError(
                f"Centering selection '{center_group}' matched 0 atoms. "
                "(Hint: for OpenMM .pdb/.cif topologies, use 'chainID ...' instead of 'segid ...'.)"
            )

    atom_ix = atoms.indices
    charges = amoeba_eval.charges[atom_ix] if amoeba_mode else atoms.charges

    # Estimate number of slices if not provided
    if n_slices is None:
        u.trajectory[0]
        box_length = u.dimensions[ax_idx]
        box_length_nm = box_length / 10.0
        n_slices = estimate_n_slices(box_length_nm, len(atoms))
        print(f"Auto-selected {n_slices} slices "
              f"(box length along {axis.upper()}: {box_length_nm:.2f} nm).")
    else:
        print(f"Using {n_slices} slices.")

    method = "classical" if classical else "Fourier + CIC binning"
    if classical and sachs:
        method += " + Sachs correction"
    if classical and correct:
        method += " + correct"
    if amoeba_mode:
        comps = ["monopole", "perm-dipole"]
        if include_induced:
            comps.append("ind-dipole")
        if include_quadrupole:
            comps.append("quadrupole")
        method += f" (AMOEBA: {' + '.join(comps)})"
    print(f"Integration method: {method}")

    if efield is not None:
        print(f"Applied electric field: {efield} V/nm")

    # Select water atoms for bulk water detection (used with -efield)
    water_atoms = None
    if efield is not None:
        for water_sel in ["resname SOL", "resname TIP3", "resname HOH",
                          "resname WAT", "resname SPC", "resname SWM4"]:
            try:
                sel = u.select_atoms(water_sel)
                if len(sel) > 0:
                    water_atoms = sel
                    print(f"Water detection: {len(water_atoms)} atoms "
                          f"(resname {water_sel.split()[-1]})")
                    break
            except Exception:
                continue
        if water_atoms is None:
            print("Warning: could not detect water atoms for bulk region "
                  "identification. Voltage estimation from slope will be skipped.")

    # Accumulate densities over frames (charge: e/nm^3, dipole: e/nm^2, quad: e/nm)
    charge_density_sum = np.zeros(n_slices, dtype=np.float64)
    if amoeba_mode:
        dip_perm_sum = np.zeros(n_slices, dtype=np.float64)
        dip_ind_sum = np.zeros(n_slices, dtype=np.float64)
        quad_sum = np.zeros(n_slices, dtype=np.float64)
    water_density_sum = np.zeros(n_slices, dtype=np.float64) if water_atoms is not None else None
    n_frames = 0
    box_length_sum = 0.0
    stride = max(1, int(stride))
    n_total_est = len(range(0, len(u.trajectory), stride))
    t_start = time.time()

    print("Processing trajectory...", flush=True)
    for ts in u.trajectory[::stride]:
        t = ts.time
        if begin is not None and t < begin:
            continue
        if end is not None and t > end:
            break
        if dt is not None and n_frames > 0:
            if abs(t % dt) > 0.01 and abs(t % dt - dt) > 0.01:
                continue

        t_f0 = time.time()
        box = ts.dimensions[:3]
        box_length = box[ax_idx]

        positions = atoms.positions[:, ax_idx]

        if center:
            com = _circular_com_1d(center_atoms, ax_idx, box_length)
            positions = positions - com + box_length / 2.0

        positions = positions % box_length

        slice_width = box_length / n_slices
        # Use dipole-conserving CIC binning in Fourier mode; keep NGP floor binning under -classical for gmx potential parity
        use_cic = not classical
        if use_cic:
            i0, i1, w0, w1 = _cic_1d_prep(positions, box_length, n_slices)
            def _bin1d(vals):
                return _cic_1d_bin(i0, i1, w0, w1, vals, n_slices)
        else:
            slice_indices = np.clip(np.floor(positions / slice_width).astype(int), 0, n_slices - 1)
            def _bin1d(vals):
                return np.bincount(slice_indices, weights=vals, minlength=n_slices)

        # Exact triclinic slice volume in nm^3 (handles orthorhombic & hexagonal boxes)
        slice_vol_nm3 = _triclinic_box_volume_A3(ts.dimensions) * 1e-3 / n_slices

        if amoeba_mode:
            pos_all_nm = u.atoms.positions.astype(np.float64) / 10.0
            mp = amoeba_eval.evaluate_1d(
                pos_all_nm, ts.dimensions, ax_idx,
                include_quadrupole=include_quadrupole,
            )
            charge_density_sum += _bin1d(mp["q"][atom_ix]) / slice_vol_nm3
            dip_perm_sum += _bin1d(mp["dip_perm"][atom_ix]) / slice_vol_nm3
            dip_ind_sum += _bin1d(mp["dip_ind"][atom_ix]) / slice_vol_nm3
            if include_quadrupole and amoeba_eval.has_quadrupoles:
                quad_sum += _bin1d(mp["quad"][atom_ix]) / slice_vol_nm3
        else:
            charge_density_sum += _bin1d(charges) / slice_vol_nm3

        # Track water density for bulk region detection
        if water_atoms is not None:
            water_pos = water_atoms.positions[:, ax_idx]
            if center:
                water_pos = water_pos - com + box_length / 2.0
            water_pos = water_pos % box_length
            water_slice_idx = np.clip(np.floor(water_pos / slice_width).astype(int), 0, n_slices - 1)
            water_density_sum += np.bincount(water_slice_idx, minlength=n_slices) / slice_vol_nm3

        box_length_sum += box_length
        n_frames += 1

        if amoeba_mode and n_frames == 2 and n_total_est > 2:
            dt_f = time.time() - t_f0
            eta_s = dt_f * max(0, n_total_est - 2)
            print(
                f"  [AMOEBA/{amoeba_eval.platform_name}] {dt_f*1000:.1f} ms/frame "
                f"(~{eta_s:.1f} s remaining for {n_total_est - 2} frames)",
                flush=True,
            )
        elif amoeba_mode and n_frames % 50 == 0:
            elapsed = time.time() - t_start
            print(
                f"  [AMOEBA/{amoeba_eval.platform_name}] {n_frames}/{n_total_est} frames "
                f"({elapsed/n_frames*1000:.1f} ms/frame)",
                flush=True,
            )

    if n_frames == 0:
        raise RuntimeError("No frames were processed. Check -b/-e/-dt/-stride options.")

    elapsed = time.time() - t_start
    print(f"Processed {n_frames} frames in {elapsed:.2f} s.")

    charge_density_e_nm3 = charge_density_sum / n_frames
    charge_density_SI = charge_density_e_nm3 * CHARGE_DENSITY_TO_SI

    avg_box_length_nm = (box_length_sum / n_frames) / 10.0
    slice_width_nm = avg_box_length_nm / n_slices
    slice_width_m = slice_width_nm * NM_TO_M

    if amoeba_mode:
        dip_perm_SI = (dip_perm_sum / n_frames) * DIPOLE_DENSITY_TO_SI
        dip_ind_SI = (dip_ind_sum / n_frames) * DIPOLE_DENSITY_TO_SI
        quad_SI = (quad_sum / n_frames) * QUAD_DENSITY_TO_SI

    if symmetrize:
        # Reflection parity across box center: rho (even), P_z (odd!), Q_zz (even!)
        charge_density_e_nm3 = (charge_density_e_nm3 + charge_density_e_nm3[::-1]) / 2.0
        charge_density_SI = (charge_density_SI + charge_density_SI[::-1]) / 2.0
        if amoeba_mode:
            dip_perm_SI = (dip_perm_SI - dip_perm_SI[::-1]) / 2.0
            dip_ind_SI = (dip_ind_SI - dip_ind_SI[::-1]) / 2.0
            quad_SI = (quad_SI + quad_SI[::-1]) / 2.0

    z_nm = (np.arange(n_slices) + 0.5) * slice_width_nm

    if classical:
        phi_q, E_q = integrate_poisson_classical(
            charge_density_SI, n_slices, slice_width_m, sachs=sachs,
            correct=correct)
    else:
        phi_q, E_q = integrate_poisson_fourier(
            charge_density_SI, n_slices, slice_width_m)

    if amoeba_mode:
        if classical:
            phi_perm, E_perm = integrate_dipole_classical(
                dip_perm_SI, n_slices, slice_width_m, sachs=sachs, correct=correct)
            phi_ind, E_ind = integrate_dipole_classical(
                dip_ind_SI, n_slices, slice_width_m, sachs=sachs, correct=correct)
        else:
            phi_perm, E_perm = integrate_dipole_fourier(
                dip_perm_SI, n_slices, slice_width_m)
            phi_ind, E_ind = integrate_dipole_fourier(
                dip_ind_SI, n_slices, slice_width_m)

        if include_quadrupole and amoeba_eval.has_quadrupoles:
            phi_quad, E_quad = compute_quadrupole_potential_1d(
                quad_SI, n_slices, slice_width_m, classical=classical)
        else:
            phi_quad = np.zeros(n_slices, dtype=np.float64)
            E_quad = np.zeros(n_slices, dtype=np.float64)

        potential = phi_q + phi_perm + phi_ind + phi_quad
        electric_field = E_q + E_perm + E_ind + E_quad
    else:
        potential = phi_q
        electric_field = E_q

    electric_field_V_nm = electric_field * NM_TO_M

    if symmetrize:
        electric_field_V_nm = (electric_field_V_nm - electric_field_V_nm[::-1]) / 2.0
        potential = (potential + potential[::-1]) / 2.0
        if amoeba_mode:
            phi_q = (phi_q + phi_q[::-1]) / 2.0
            phi_perm = (phi_perm + phi_perm[::-1]) / 2.0
            phi_ind = (phi_ind + phi_ind[::-1]) / 2.0
            phi_quad = (phi_quad + phi_quad[::-1]) / 2.0

    legends = ["System"]

    write_xvg(output_charge, z_nm, [charge_density_e_nm3],
              "Charge density", f"{axis.upper()} (nm)", "Charge density (e/nm^3)",
              legends, xvg_format)
    print(f"Wrote charge density to {output_charge}")

    write_xvg(output_field, z_nm, [electric_field_V_nm],
              "Electric field" + (" (AMOEBA total)" if amoeba_mode else ""),
              f"{axis.upper()} (nm)", "E (V/nm)",
              legends, xvg_format)
    print(f"Wrote electric field to {output_field}")

    write_xvg(output_potential, z_nm, [potential],
              "Electrostatic potential" + (" (AMOEBA total)" if amoeba_mode else ""),
              f"{axis.upper()} (nm)", "Potential (V)",
              legends, xvg_format)
    print(f"Wrote potential to {output_potential}")

    if amoeba_mode and output_components:
        write_xvg(
            output_components,
            z_nm,
            [potential, phi_q, phi_perm, phi_ind, phi_quad],
            "AMOEBA electrostatic potential decomposition",
            f"{axis.upper()} (nm)",
            "Potential (V)",
            ["Total", "Monopole", "Permanent dipole", "Induced dipole", "Quadrupole"],
            xvg_format,
        )
        print(f"Wrote AMOEBA component breakdown to {output_components}")

    pot_drop = potential[-1] - potential[0]
    pot_min = np.min(potential)
    pot_max = np.max(potential)
    print(f"\n--- Summary ---")
    print(f"Box length along {axis.upper()}: {avg_box_length_nm:.3f} nm")
    print(f"Number of slices: {n_slices}")
    print(f"Slice width: {slice_width_nm:.4f} nm")
    print(f"Frames analyzed: {n_frames}")
    print(f"Potential range: [{pot_min:.4f}, {pot_max:.4f}] V")
    if amoeba_mode:
        print(f"  Monopole range:         [{phi_q.min():.4f}, {phi_q.max():.4f}] V")
        print(f"  Permanent dipole range: [{phi_perm.min():.4f}, {phi_perm.max():.4f}] V")
        print(f"  Induced dipole range:   [{phi_ind.min():.4f}, {phi_ind.max():.4f}] V")
        print(f"  Quadrupole range:       [{phi_quad.min():.4f}, {phi_quad.max():.4f}] V")
    print(f"Potential drop (last - first): {pot_drop:.4f} V")

    rho_integral = np.sum(charge_density_e_nm3) * slice_width_nm
    if abs(rho_integral) > 0.01:
        warnings.warn(
            f"Integrated charge density along the axis is {rho_integral:.4f} "
            f"e/nm^2, which is not close to zero. This may indicate a net "
            f"charge in the system or insufficient sampling. The potential "
            f"profile may show a linear drift."
        )

    # --- Applied electric field analysis ---
    if efield is not None:
        voltage_exact = efield * avg_box_length_nm
        print(f"\n--- Applied electric field analysis ---")
        print(f"Applied field E_z: {efield} V/nm")
        print(f"Average box length: {avg_box_length_nm:.4f} nm")
        print(f"Applied voltage V = E_z * L_z: {voltage_exact*1000:.1f} mV")

        # Total potential = reaction potential - E * z
        total_potential = potential - efield * z_nm

        # Total electric field = reaction field + applied field
        total_field_V_nm = electric_field_V_nm + efield

        write_xvg(output_total, z_nm, [total_potential],
                  "Total electrostatic potential (reaction + applied field)",
                  f"{axis.upper()} (nm)", "Potential (V)",
                  ["Total"], xvg_format)
        print(f"Wrote total potential to {output_total}")

        # Detect water regions and measure slope
        water_density = water_density_sum / n_frames if water_density_sum is not None else None
        water_mask = detect_water_regions(water_density, z_nm)

        if water_mask is not None and water_mask.sum() >= 3:
            n_water_slices = water_mask.sum()
            z_water_ranges = []
            in_region = False
            for i in range(len(water_mask)):
                if water_mask[i] and not in_region:
                    start = z_nm[i]
                    in_region = True
                elif not water_mask[i] and in_region:
                    z_water_ranges.append((start, z_nm[i - 1]))
                    in_region = False
            if in_region:
                z_water_ranges.append((start, z_nm[-1]))

            print(f"Detected {len(z_water_ranges)} bulk water region(s) "
                  f"({n_water_slices} slices):")
            for r_start, r_end in z_water_ranges:
                print(f"  z = {r_start:.2f} - {r_end:.2f} nm")

            # Measure slope of reaction potential in water
            slope, slopes, r_squareds = measure_water_slope(
                potential, z_nm, water_mask)

            if slope is not None:
                # Report per-region slopes
                print(f"\nReaction potential slope in water (per region):")
                for i, (sl, rsq) in enumerate(zip(slopes, r_squareds)):
                    print(f"  Region {i+1}: slope = {sl:.4f} V/nm "
                          f"(R^2 = {rsq:.4f})")

                voltage_from_slope = slope * avg_box_length_nm
                print(f"Average slope: {slope:.4f} V/nm")
                print(f"Voltage from slope (E_slope * L_z): "
                      f"{voltage_from_slope*1000:.1f} mV")
                print(f"Voltage from E_applied * L_z:       "
                      f"{voltage_exact*1000:.1f} mV")
                recovery = slope / efield * 100 if efield != 0 else 0
                print(f"Recovery: {recovery:.1f}%")

                # Also measure slope of reaction E field in water
                E_water = electric_field_V_nm[water_mask]
                avg_E_water = E_water.mean()
                print(f"\nAverage reaction E field in water: "
                      f"{avg_E_water:.4f} V/nm")
                print(f"Expected (= -E_applied):           "
                      f"{-efield:.4f} V/nm")

                # Total E field in water (should be ~0 for perfect conductor)
                avg_total_E_water = total_field_V_nm[water_mask].mean()
                print(f"Average total E field in water:     "
                      f"{avg_total_E_water:.4f} V/nm (ideal: 0)")
        else:
            print("Could not detect bulk water regions for slope analysis.")


def main():
    parser = argparse.ArgumentParser(
        description="Calculate electrostatic potential along a box axis "
                    "from MD simulations (GROMACS, CHARMM/Drude, and AMOEBA).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
Examples:
  %(prog)s -s topol.tpr -f traj.xtc -center
  %(prog)s -s topol.tpr -f traj.xtc -n index.ndx -center
  %(prog)s -s topol.tpr -f traj.xtc -d Z -sl 500 -center -group "not resname SOL"
  %(prog)s -s topol.tpr -f traj.xtc -symm -center-group "resname POPC"
  %(prog)s -s topol.tpr -f traj.xtc -classical -sachs -sl 300
  %(prog)s -s system.pdb -f traj.dcd -amoeba-ff amoeba2018.xml lipid.xml -center -center-group "resname POPE"
  %(prog)s -s system.cif -f traj.dcd -amoeba-system system.xml -stride 2 -2Dmap XZ -center
"""
    )

    # Input files
    parser.add_argument("-s", dest="tpr", required=True,
                        help="Input topology/structure file (.tpr, .psf, or .pdb/.cif for AMOEBA)")
    parser.add_argument("-f", dest="traj", required=True,
                        help="Input trajectory file (.xtc, .trr, .dcd, .gro, ...)")
    parser.add_argument("-n", dest="ndx", default=None,
                        help="GROMACS index file (.ndx) for group selection. "
                             "When provided, groups are chosen interactively "
                             "(overrides -group and -center-group).")

    # Output files
    parser.add_argument("-o", dest="output_potential", default="potential.xvg",
                        help="Output: electrostatic potential (default: potential.xvg)")
    parser.add_argument("-oc", dest="output_charge", default="charge.xvg",
                        help="Output: charge density (default: charge.xvg)")
    parser.add_argument("-of", dest="output_field", default="field.xvg",
                        help="Output: electric field (default: field.xvg)")
    parser.add_argument("-ot", dest="output_total", default="potential_total.xvg",
                        help="Output: total potential with applied field "
                             "(default: potential_total.xvg, requires -efield)")
    parser.add_argument("-od", dest="output_components", default=None,
                        help="Output: AMOEBA multipole component decomposition "
                             "(1D default: potential_components.xvg; in 2D mode, "
                             "writes <stem>_{monopole,perm_dipole,ind_dipole,quadrupole}.dat)")

    # Analysis options
    parser.add_argument("-d", dest="axis", default="Z", choices=["X", "Y", "Z"],
                        help="Axis along which to compute the potential (default: Z)")
    parser.add_argument("-sl", dest="n_slices", nargs="+", type=int, default=None,
                        help="Number of slices (1 integer for 1D or square 2D; "
                             "2 integers N1 N2 allowed with -2Dmap; default: auto)")
    parser.add_argument("-b", dest="begin", type=float, default=None,
                        help="First frame time to read (ps)")
    parser.add_argument("-e", dest="end", type=float, default=None,
                        help="Last frame time to read (ps)")
    parser.add_argument("-dt", dest="dt", type=float, default=None,
                        help="Only use frames at multiples of dt (ps)")
    parser.add_argument("-stride", dest="stride", type=int, default=1,
                        help="Read every N-th trajectory frame (default: 1)")

    # Centering and symmetrization
    parser.add_argument("-center", action="store_true",
                        help="Center coordinates w.r.t. periodic center of mass of "
                             "center-group each frame")
    parser.add_argument("-symm", action="store_true",
                        help="Symmetrize profiles around center (implies -center)")
    parser.add_argument("-group", dest="group", default=None,
                        help="MDAnalysis selection for atoms to include "
                             '(default: "all"). Ignored if -n is provided.')
    parser.add_argument("-center-group", dest="center_group", default=None,
                        help="MDAnalysis selection for centering group "
                             "(default: same as -group). Ignored if -n is provided.")

    # Integration method
    parser.add_argument("-classical", action="store_true",
                        help="Use classical real-space double integration "
                             "instead of Fourier (reproduces gmx potential behavior)")
    parser.add_argument("-sachs", action="store_true",
                        help="With -classical: apply Sachs et al. correction "
                             "(enforce equal potential on both box sides)")
    parser.add_argument("-correct", action="store_true",
                        help="With -classical: apply the gmx potential -correct "
                             "procedure (subtract mean charge density and mean "
                             "electric field to remove linear drift)")

    # 2D potential maps
    parser.add_argument("-2Dmap", dest="map2d", default=None,
                        metavar="PLANE",
                        help="Compute 2D potential map on the given plane "
                             "(e.g., XZ, XY, YZ). Charges (and AMOEBA multipoles) "
                             "are averaged over the third axis. Uses 2D Fourier solver. "
                             "Output: potential_2d.dat, charge_2d.dat.")
    parser.add_argument("-2Defield", dest="efield_2d", nargs=3, type=float,
                        default=None, metavar=("EX", "EY", "EZ"),
                        help="Applied electric field for 2D maps: three "
                             "components Ex Ey Ez in V/nm (from GROMACS mdp "
                             "electric-field-x/y/z). The in-plane components "
                             "are added as a linear ramp to produce the total "
                             "potential (potential_total_2d.dat). Requires "
                             "-2Dmap.")

    # Applied electric field
    parser.add_argument("-efield", dest="efield", type=float, default=None,
                        help="Applied external electric field in V/nm (from "
                             "GROMACS mdp electric-field-z). Computes total "
                             "potential (reaction + applied ramp), detects "
                             "bulk water regions, and reports the applied "
                             "voltage V = E * L_z.")

    # AMOEBA polarizable multipole options (requires OpenMM; GPU strongly recommended)
    amoeba_grp = parser.add_argument_group(
        "AMOEBA polarizable multipole options (requires OpenMM; GPU strongly recommended)"
    )
    amoeba_grp.add_argument("-amoeba-ff", dest="amoeba_ff", nargs="+", default=None,
                            metavar="XML",
                            help="Enable AMOEBA mode using OpenMM force field XML file(s) "
                                 "(e.g., amoeba2018.xml lipid.xml). Use .pdb or .cif for -s.")
    amoeba_grp.add_argument("-amoeba-bonds", dest="amoeba_bonds", nargs="+", default=None,
                            metavar="XML",
                            help="Optional OpenMM custom residue bond-definition XML file(s) "
                                 "(used with -amoeba-ff).")
    amoeba_grp.add_argument("-amoeba-system", dest="amoeba_system", default=None,
                            metavar="SYSTEM_XML",
                            help="Enable AMOEBA mode from an already-serialized OpenMM "
                                 "System XML (preserves exact polarization/PME settings).")
    amoeba_grp.add_argument("-amoeba-polarization", dest="amoeba_polarization",
                            default="mutual", choices=["mutual", "extrapolated", "direct"],
                            help="AMOEBA polarization model when using -amoeba-ff "
                                 "(default: mutual; 'extrapolated' uses fast OPT-3).")
    amoeba_grp.add_argument("-amoeba-cutoff", dest="amoeba_cutoff", type=float, default=0.8,
                            help="AMOEBA PME direct-space cutoff in nm (default: 0.8).")
    amoeba_grp.add_argument("-amoeba-ewald-tol", dest="amoeba_ewald_tol", type=float, default=5e-4,
                            help="AMOEBA PME Ewald error tolerance (default: 5e-4).")
    amoeba_grp.add_argument("-amoeba-mutual-eps", dest="amoeba_mutual_eps", type=float, default=1e-5,
                            help="Mutual polarization SCF tolerance (default: 1e-5).")
    amoeba_grp.add_argument("-no-quadrupole", dest="no_quadrupole", action="store_true",
                            help="Exclude the local atomic quadrupole contribution "
                                 "(included by default in AMOEBA mode).")
    amoeba_grp.add_argument("-no-induced", dest="no_induced", action="store_true",
                            help="Skip induced dipoles in AMOEBA mode (fast CPU preview of "
                                 "monopole + permanent dipole + quadrupole only).")
    amoeba_grp.add_argument("-platform", dest="platform", default="auto",
                            choices=["auto", "CUDA", "OpenCL", "CPU", "Reference"],
                            help="OpenMM platform for AMOEBA mode (default: auto, prefers "
                                 "CUDA/OpenCL GPU and warns on CPU fallback).")
    amoeba_grp.add_argument("-require-gpu", dest="require_gpu", action="store_true",
                            help="In AMOEBA mode, exit with an error if no CUDA/OpenCL GPU "
                                 "platform is available.")

    # Output format
    parser.add_argument("-xvg", dest="xvg_format", default="xmgrace",
                        choices=["xmgrace", "xmgr", "none"],
                        help="XVG output format (default: xmgrace)")

    args = parser.parse_args()

    if args.amoeba_ff and args.amoeba_system:
        parser.error("Cannot specify both -amoeba-ff and -amoeba-system.")

    if args.sachs and not args.classical:
        print("Note: -sachs has no effect without -classical (Fourier method "
              "is inherently periodic).")

    if args.correct and not args.classical:
        print("Note: -correct has no effect without -classical (Fourier method "
              "does not need drift correction).")

    if args.correct and args.sachs:
        print("Note: -correct and -sachs both remove linear drift. "
              "Using both simultaneously is redundant.")

    if args.ndx and (args.group or args.center_group):
        print("Note: -n overrides -group and -center-group. "
              "Groups will be selected interactively from the index file.")

    if args.efield_2d is not None and args.map2d is None:
        print("Note: -2Defield requires -2Dmap. Ignoring -2Defield.")

    amoeba_kwargs = dict(
        amoeba_ff=args.amoeba_ff,
        amoeba_bonds=args.amoeba_bonds,
        amoeba_system=args.amoeba_system,
        amoeba_polarization=args.amoeba_polarization,
        amoeba_cutoff=args.amoeba_cutoff,
        amoeba_ewald_tol=args.amoeba_ewald_tol,
        amoeba_mutual_eps=args.amoeba_mutual_eps,
        include_quadrupole=not args.no_quadrupole,
        include_induced=not args.no_induced,
        platform=args.platform,
        require_gpu=args.require_gpu,
    )

    n_slices_1d = None
    if args.n_slices is not None:
        if args.map2d is None:
            if len(args.n_slices) != 1:
                parser.error("-sl takes a single integer in 1D mode (2 integers are only for -2Dmap).")
            n_slices_1d = args.n_slices[0]
        else:
            if len(args.n_slices) not in (1, 2):
                parser.error("-sl takes 1 or 2 integers in -2Dmap mode.")

    if args.map2d is not None:
        compute_potential_2d(
            tpr_file=args.tpr,
            traj_file=args.traj,
            plane=args.map2d,
            output_potential="potential_2d.dat",
            output_charge="charge_2d.dat",
            output_total="potential_total_2d.dat",
            output_components=args.output_components,
            n_slices=args.n_slices,
            begin=args.begin,
            end=args.end,
            dt=args.dt,
            stride=args.stride,
            center=args.center,
            group=args.group,
            center_group=args.center_group,
            ndx_file=args.ndx,
            efield=args.efield_2d,
            xvg_format=args.xvg_format,
            **amoeba_kwargs,
        )
        return

    out_comp_1d = (
        args.output_components
        if args.output_components is not None
        else "potential_components.xvg"
    )
    compute_potential(
        tpr_file=args.tpr,
        traj_file=args.traj,
        output_potential=args.output_potential,
        output_charge=args.output_charge,
        output_field=args.output_field,
        output_total=args.output_total,
        output_components=out_comp_1d,
        axis=args.axis,
        n_slices=n_slices_1d,
        begin=args.begin,
        end=args.end,
        dt=args.dt,
        stride=args.stride,
        center=args.center,
        symmetrize=args.symm,
        group=args.group,
        center_group=args.center_group,
        ndx_file=args.ndx,
        classical=args.classical,
        sachs=args.sachs,
        correct=args.correct,
        efield=args.efield,
        xvg_format=args.xvg_format,
        **amoeba_kwargs,
    )


if __name__ == "__main__":
    main()
