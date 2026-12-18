#!/usr/bin/env python3
"""
OpenMM AMOEBA multipole backend for potential.py (Kopec-Lab/membrane-potential-tool).

Evaluates per-frame atomic monopoles (q), lab-frame permanent dipoles (mu_perm),
self-consistent induced dipoles (mu_ind), and lab-frame traceless quadrupoles
(Q_lab) for AMOEBA trajectories via OpenMM's AmoebaMultipoleForce.

This module is imported lazily by potential.py only when AMOEBA mode is enabled,
so standard GROMACS / CHARMM / Drude workflows never require OpenMM installed.

See AMOEBA_THEORY.md for the full mathematical derivation and OpenMM multipole
conventions verified against explicit point-charge test systems.
"""

from __future__ import annotations

import math
import os
import warnings
import numpy as np


def _import_openmm():
    """Import OpenMM lazily with a clear installation message if missing."""
    try:
        import openmm as mm
        import openmm.app as app
        import openmm.unit as u
    except ImportError as exc:
        raise RuntimeError(
            "AMOEBA electrostatic potential calculation requires OpenMM.\n"
            "Install OpenMM (GPU-enabled build recommended for AMOEBA PME):\n"
            "  conda install -c conda-forge openmm\n"
            "or see https://openmm.org"
        ) from exc
    return mm, app, u


def box_matrix_nm_from_dimensions(dimensions_A: np.ndarray) -> tuple[np.ndarray, float]:
    """Build exact lower-triangular box matrix H (nm, rows = a, b, c) and volume (nm^3).

    Follows the standard crystallographic / OpenMM / MDAnalysis convention:
        a = (Lx, 0, 0)
        b = (bx, by, 0)
        c = (cx, cy, cz)
    Angles within 1e-3 deg of 90 deg are snapped to exact 0.0 off-diagonal
    entries so OpenMM CUDA treats orthorhombic boxes as rectangular rather
    than rejecting tiny floating-point cos(pi/2) ~ 6e-17 shear terms.
    """
    a_nm = float(dimensions_A[0]) / 10.0
    b_nm = float(dimensions_A[1]) / 10.0
    c_nm = float(dimensions_A[2]) / 10.0
    alpha = float(dimensions_A[3]) if len(dimensions_A) >= 6 and dimensions_A[3] > 0 else 90.0
    beta = float(dimensions_A[4]) if len(dimensions_A) >= 6 and dimensions_A[4] > 0 else 90.0
    gamma = float(dimensions_A[5]) if len(dimensions_A) >= 6 and dimensions_A[5] > 0 else 90.0

    def _cos_deg(ang):
        return 0.0 if abs(ang - 90.0) < 1e-3 else math.cos(math.radians(ang))

    ca = _cos_deg(alpha)
    cb = _cos_deg(beta)
    cg = _cos_deg(gamma)
    sg = 1.0 if cg == 0.0 else math.sqrt(max(1.0 - cg * cg, 1e-12))

    bx = b_nm * cg
    by = b_nm * sg
    cx = c_nm * cb
    cy = c_nm * (ca - cb * cg) / sg if (ca != 0.0 or (cb != 0.0 and cg != 0.0)) else 0.0
    cz_sq = c_nm * c_nm - cx * cx - cy * cy
    cz = math.sqrt(max(cz_sq, 1e-12))

    H = np.array(
        [
            [a_nm, 0.0, 0.0],
            [bx, by, 0.0],
            [cx, cy, cz],
        ],
        dtype=np.float64,
    )
    vol_nm3 = abs(a_nm * by * cz)
    return H, vol_nm3


def load_openmm_structure(struct_file: str, bond_xmls: list[str] | None = None):
    """Load an OpenMM Topology from .pdb or .cif (with optional custom bond XMLs)."""
    _, app, _ = _import_openmm()

    if bond_xmls:
        for bf in bond_xmls:
            if not os.path.exists(bf):
                raise FileNotFoundError(f"AMOEBA bond definition XML not found: {bf}")
            app.Topology.loadBondDefinitions(bf)

    ext = os.path.splitext(struct_file)[1].lower()
    if ext in (".cif", ".mmcif", ".pdbx"):
        struct = app.PDBxFile(struct_file)
    elif ext in (".pdb", ".ent"):
        struct = app.PDBFile(struct_file)
    else:
        raise ValueError(
            f"Unsupported structure file '{struct_file}' for AMOEBA mode. "
            "Use a .pdb or .cif/.mmcif structure file."
        )
    return struct.topology


def select_openmm_platform(platform_name: str = "auto", require_gpu: bool = False):
    """Select an OpenMM Platform, preferring GPU and warning clearly on CPU fallback.

    Returns (platform, resolved_name, is_gpu).
    """
    mm, _, _ = _import_openmm()
    avail = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    gpu_platforms = ("CUDA", "OpenCL")

    if platform_name.lower() == "auto":
        chosen = None
        for cand in ("CUDA", "OpenCL", "CPU", "Reference"):
            if cand in avail:
                chosen = cand
                break
        if chosen is None:
            raise RuntimeError(f"No usable OpenMM platform found (available: {avail}).")
    else:
        # Case-insensitive lookup against available platforms
        lut = {name.lower(): name for name in avail}
        if platform_name.lower() not in lut:
            raise RuntimeError(
                f"Requested OpenMM platform '{platform_name}' is not available. "
                f"Available platforms: {', '.join(avail)}"
            )
        chosen = lut[platform_name.lower()]

    is_gpu = chosen in gpu_platforms
    if require_gpu and not is_gpu:
        raise RuntimeError(
            f"-require-gpu was specified, but no GPU OpenMM platform (CUDA/OpenCL) is available "
            f"(available: {', '.join(avail)})."
        )

    if not is_gpu:
        warnings.warn(
            f"AMOEBA induced-dipole evaluation is running on OpenMM '{chosen}' (no GPU). "
            "AMOEBA PME polarization is strongly recommended on a CUDA/OpenCL GPU "
            "(typically 20-200x faster). On CPU, consider using -stride or -no-induced "
            "for a quick preview.",
            RuntimeWarning,
            stacklevel=2,
        )

    return mm.Platform.getPlatformByName(chosen), chosen, is_gpu


def _min_image_vectors(dr: np.ndarray, H: np.ndarray, H_inv: np.ndarray) -> np.ndarray:
    """Apply triclinic minimum-image convention to displacement vectors (in nm)."""
    frac = dr @ H_inv
    frac -= np.round(frac)
    return frac @ H


class AmoebaMultipoleEvaluator:
    """Evaluate per-frame AMOEBA monopoles, permanent/induced dipoles, and quadrupoles.

    Parameters
    ----------
    struct_file : str
        Structure file (.pdb or .cif) providing topology and atom ordering matching
        the trajectory.
    ff_xmls : list of str, or None
        OpenMM AMOEBA force field XML file(s). Mutually exclusive with system_xml.
    bond_xmls : list of str, or None
        Optional OpenMM residue bond definition XML file(s) (used with ff_xmls).
    system_xml : str or None
        Path to an already-serialized OpenMM System XML (preserves exact simulation
        polarization type, PME settings, and custom parameters).
    polarization : str
        AMOEBA polarization type when building from ff_xmls: "mutual" (default),
        "extrapolated" (OPT-3), or "direct".
    cutoff_nm : float
        Direct-space PME cutoff in nm (default: 0.8).
    ewald_tol : float
        PME Ewald error tolerance (default: 5e-4).
    mutual_eps : float
        SCF convergence tolerance for mutual polarization (default: 1e-5).
    include_induced : bool
        If True (default), create an OpenMM Context and evaluate self-consistent
        induced dipoles each frame. If False (-no-induced), skip the OpenMM Context
        entirely and compute lab-frame permanent dipoles and quadrupoles in NumPy.
    platform_name : str
        OpenMM platform name: "auto", "CUDA", "OpenCL", "CPU", or "Reference".
    require_gpu : bool
        If True and include_induced is True, raise an error if no GPU platform is found.
    """

    def __init__(
        self,
        struct_file: str,
        ff_xmls: list[str] | None = None,
        bond_xmls: list[str] | None = None,
        system_xml: str | None = None,
        polarization: str = "mutual",
        cutoff_nm: float = 0.8,
        ewald_tol: float = 5e-4,
        mutual_eps: float = 1e-5,
        include_induced: bool = True,
        platform_name: str = "auto",
        require_gpu: bool = False,
    ):
        mm, app, u = _import_openmm()
        self._mm = mm
        self._u = u
        self.include_induced = include_induced
        self._verified_rotation = False

        if bool(ff_xmls) == bool(system_xml):
            raise ValueError(
                "Specify either -amoeba-ff (force field XML files) OR -amoeba-system "
                "(serialized OpenMM System XML), not both."
            )

        self.topology = load_openmm_structure(struct_file, bond_xmls=bond_xmls)
        n_top = self.topology.getNumAtoms()

        if system_xml is not None:
            if not os.path.exists(system_xml):
                raise FileNotFoundError(f"AMOEBA System XML not found: {system_xml}")
            print(f"Loading serialized OpenMM System from {system_xml}...")
            with open(system_xml, "r") as fh:
                self.system = mm.XmlSerializer.deserialize(fh.read())
            # Strip non-multipole forces (barostats, thermostats, bonded, vdW) so
            # postprocessing Context creation & setPositions stay lean and fast!
            # Keep ONLY AmoebaMultipoleForce in the evaluation system.
            for idx in range(self.system.getNumForces() - 1, -1, -1):
                if not isinstance(self.system.getForce(idx), mm.AmoebaMultipoleForce):
                    self.system.removeForce(idx)
        else:
            for xf in ff_xmls:
                if not os.path.exists(xf):
                    raise FileNotFoundError(f"AMOEBA force field XML not found: {xf}")
            print(f"Building OpenMM AMOEBA System ({polarization} polarization) from {', '.join(ff_xmls)}...")
            ff = app.ForceField(*ff_xmls)
            create_kwargs = dict(
                nonbondedMethod=app.PME,
                nonbondedCutoff=cutoff_nm * u.nanometer,
                vdwCutoff=1.2 * u.nanometer,
                ewaldErrorTolerance=ewald_tol,
                polarization=polarization,
                constraints=None,
                rigidWater=False,
                removeCMMotion=False,
            )
            if polarization == "mutual":
                create_kwargs["mutualInducedTargetEpsilon"] = mutual_eps
            self.system = ff.createSystem(self.topology, **create_kwargs)
            # Strip non-multipole forces for fast Context creation & evaluation
            for idx in range(self.system.getNumForces() - 1, -1, -1):
                if not isinstance(self.system.getForce(idx), mm.AmoebaMultipoleForce):
                    self.system.removeForce(idx)

        mp_forces = [
            f for f in self.system.getForces()
            if isinstance(f, mm.AmoebaMultipoleForce)
        ]
        if not mp_forces:
            raise RuntimeError(
                "No AmoebaMultipoleForce found in the OpenMM System. "
                "Verify that you supplied AMOEBA force field / System XML files."
            )
        self.mp = mp_forces[0]
        self.n_atoms = self.mp.getNumMultipoles()
        if self.n_atoms != n_top:
            raise RuntimeError(
                f"Atom count mismatch: structure '{struct_file}' has {n_top} atoms "
                f"but AmoebaMultipoleForce has {self.n_atoms} multipoles."
            )

        # Report resolved polarization mode from AmoebaMultipoleForce
        pol_names = {
            mm.AmoebaMultipoleForce.Mutual: "mutual",
            mm.AmoebaMultipoleForce.Extrapolated: "extrapolated",
            mm.AmoebaMultipoleForce.Direct: "direct",
        }
        self.polarization_mode = pol_names.get(self.mp.getPolarizationType(), "unknown")

        # Extract static multipole parameters once
        self.charges = np.empty(self.n_atoms, dtype=np.float64)
        self.dip_local = np.empty((self.n_atoms, 3), dtype=np.float64)
        self.quad_local = np.empty((self.n_atoms, 3, 3), dtype=np.float64)
        self.axis_type = np.empty(self.n_atoms, dtype=np.int32)
        self.z_atom = np.empty(self.n_atoms, dtype=np.int32)
        self.x_atom = np.empty(self.n_atoms, dtype=np.int32)
        self.y_atom = np.empty(self.n_atoms, dtype=np.int32)

        e_unit = u.elementary_charge
        dip_unit = u.elementary_charge * u.nanometer
        quad_unit = u.elementary_charge * (u.nanometer ** 2)

        for i in range(self.n_atoms):
            ch, dip, quad, at, iz, ix, iy, _thole, _damp, _pol = self.mp.getMultipoleParameters(i)
            self.charges[i] = ch.value_in_unit(e_unit)
            self.dip_local[i, 0] = dip[0].value_in_unit(dip_unit)
            self.dip_local[i, 1] = dip[1].value_in_unit(dip_unit)
            self.dip_local[i, 2] = dip[2].value_in_unit(dip_unit)
            self.quad_local[i] = np.array(
                [qv.value_in_unit(quad_unit) for qv in quad], dtype=np.float64
            ).reshape(3, 3)
            self.axis_type[i] = at
            self.z_atom[i] = iz
            self.x_atom[i] = ix
            self.y_atom[i] = iy

        self.has_quadrupoles = bool(np.any(np.abs(self.quad_local) > 0.0))

        # Precompute index lists per OpenMM AMOEBA axis type for fast vectorized rotation
        self._idx_zthenx = np.where(self.axis_type == mm.AmoebaMultipoleForce.ZThenX)[0]
        self._idx_bisector = np.where(self.axis_type == mm.AmoebaMultipoleForce.Bisector)[0]
        self._idx_zbisect = np.where(self.axis_type == mm.AmoebaMultipoleForce.ZBisect)[0]
        self._idx_threefold = np.where(self.axis_type == mm.AmoebaMultipoleForce.ThreeFold)[0]
        self._idx_zonly = np.where(self.axis_type == mm.AmoebaMultipoleForce.ZOnly)[0]
        self._zthenx_has_y = self.y_atom[self._idx_zthenx] >= 0 if len(self._idx_zthenx) else np.array([], dtype=bool)

        # Build OpenMM Context only when induced dipoles are requested
        self.ctx = None
        self.platform_name = "NumPy (no-induced)"
        self.is_gpu = False
        if self.include_induced:
            plat, resolved_name, is_gpu = select_openmm_platform(
                platform_name=platform_name, require_gpu=require_gpu
            )
            self.platform_name = resolved_name
            self.is_gpu = is_gpu
            self.ctx = mm.Context(self.system, mm.VerletIntegrator(0.001), plat)
            print(
                f"AMOEBA evaluator ready: {self.n_atoms} atoms | "
                f"polarization={self.polarization_mode} | OpenMM platform={self.platform_name}"
                + (" (GPU)" if self.is_gpu else " (CPU — GPU recommended for speed)")
            )
        else:
            print(
                f"AMOEBA evaluator ready: {self.n_atoms} atoms | "
                "mode=permanent-only (-no-induced, NumPy)"
            )
            warnings.warn(
                "-no-induced is enabled: induced dipoles are skipped. For polarizable "
                "membranes and CompEL systems, induced dipoles typically contribute ~50% "
                "of transmembrane voltage screening and >50% of the bilayer dipole potential.",
                RuntimeWarning,
                stacklevel=2,
            )

    def compute_rotation_matrices(
        self, pos_nm: np.ndarray, H: np.ndarray, H_inv: np.ndarray
    ) -> np.ndarray:
        """Compute local->lab frame rotation matrices R of shape (N, 3, 3).

        Columns of R[i] are the local unit vectors (e_x, e_y, e_z) in the lab frame,
        so:
            v_lab = R @ v_local
            Q_lab = R @ Q_local @ R.T

        Implements all 6 OpenMM AmoebaMultipoleForce axis conventions:
            ZThenX (including chiral y_atom reflection when dot(r_y - r_i, e_y) > 0),
            Bisector, ZBisect, ThreeFold (e_x from x_atom), ZOnly, and NoAxisType.
        """
        n = self.n_atoms
        ex = np.zeros((n, 3), dtype=np.float64)
        ey = np.zeros((n, 3), dtype=np.float64)
        ez = np.zeros((n, 3), dtype=np.float64)
        ex[:, 0] = 1.0
        ey[:, 1] = 1.0
        ez[:, 2] = 1.0

        def _norm(v: np.ndarray) -> np.ndarray:
            mag = np.linalg.norm(v, axis=1, keepdims=True)
            return v / np.where(mag > 1e-12, mag, 1.0)

        def _vec(dst_idx: np.ndarray, src_idx: np.ndarray) -> np.ndarray:
            return _min_image_vectors(pos_nm[dst_idx] - pos_nm[src_idx], H, H_inv)

        # 1. ZThenX (with OpenMM chiral mirror check if y_atom >= 0)
        idx = self._idx_zthenx
        if len(idx):
            vz = _norm(_vec(self.z_atom[idx], idx))
            vx = _norm(_vec(self.x_atom[idx], idx))
            vx = _norm(vx - np.sum(vx * vz, axis=1, keepdims=True) * vz)
            vy = np.cross(vz, vx)
            if np.any(self._zthenx_has_y):
                sel = np.where(self._zthenx_has_y)[0]
                yi = idx[sel]
                ry = _vec(self.y_atom[yi], yi)
                # OpenMM flips local y-axis when dot(r_y - r_i, e_z x e_x) > 0
                # (equivalently dot(r_y - r_i, (r_x - r_i) x (r_z - r_i)) < 0)
                flip = np.sum(ry * vy[sel], axis=1) > 0.0
                if np.any(flip):
                    vy[sel[flip]] *= -1.0
            ex[idx], ey[idx], ez[idx] = vx, vy, vz

        # 2. Bisector (always right-handed in OpenMM; y_atom is ignored)
        idx = self._idx_bisector
        if len(idx):
            uz = _norm(_vec(self.z_atom[idx], idx))
            ux = _norm(_vec(self.x_atom[idx], idx))
            vz = _norm(uz + ux)
            vx = _norm(ux - np.sum(ux * vz, axis=1, keepdims=True) * vz)
            vy = np.cross(vz, vx)
            ex[idx], ey[idx], ez[idx] = vx, vy, vz

        # 3. ZBisect
        idx = self._idx_zbisect
        if len(idx):
            vz = _norm(_vec(self.z_atom[idx], idx))
            ux = _norm(_vec(self.x_atom[idx], idx))
            uy = _norm(_vec(self.y_atom[idx], idx))
            vx = _norm(ux + uy)
            vx = _norm(vx - np.sum(vx * vz, axis=1, keepdims=True) * vz)
            vy = np.cross(vz, vx)
            ex[idx], ey[idx], ez[idx] = vx, vy, vz

        # 4. ThreeFold (e_z = norm(u_z + u_x + u_y), e_x orthogonalized from u_x)
        idx = self._idx_threefold
        if len(idx):
            uz = _norm(_vec(self.z_atom[idx], idx))
            ux = _norm(_vec(self.x_atom[idx], idx))
            uy = _norm(_vec(self.y_atom[idx], idx))
            vz = _norm(uz + ux + uy)
            vx = _norm(ux - np.sum(ux * vz, axis=1, keepdims=True) * vz)
            vy = np.cross(vz, vx)
            ex[idx], ey[idx], ez[idx] = vx, vy, vz

        # 5. ZOnly (axially symmetric along z; arbitrary orthonormal x, y)
        idx = self._idx_zonly
        if len(idx):
            vz = _norm(_vec(self.z_atom[idx], idx))
            ref = np.zeros_like(vz)
            ref[:, 0] = 1.0
            bad = np.abs(vz[:, 0]) > 0.866
            if np.any(bad):
                ref[bad] = [0.0, 1.0, 0.0]
            vx = _norm(ref - np.sum(ref * vz, axis=1, keepdims=True) * vz)
            vy = np.cross(vz, vx)
            ex[idx], ey[idx], ez[idx] = vx, vy, vz

        return np.stack([ex, ey, ez], axis=2)

    def _extract_vec3_component(self, vec3_list, axis_idx: int) -> np.ndarray:
        """Fast extraction of a single Cartesian component from OpenMM Vec3 list."""
        n = self.n_atoms
        if axis_idx == 0:
            return np.fromiter((v.x for v in vec3_list), dtype=np.float64, count=n)
        if axis_idx == 1:
            return np.fromiter((v.y for v in vec3_list), dtype=np.float64, count=n)
        return np.fromiter((v.z for v in vec3_list), dtype=np.float64, count=n)

    def _extract_vec3_array(self, vec3_list) -> np.ndarray:
        """Fast extraction of full (N, 3) float64 array from OpenMM Vec3 list."""
        flat = np.fromiter(
            (c for v in vec3_list for c in (v.x, v.y, v.z)),
            dtype=np.float64,
            count=3 * self.n_atoms,
        )
        return flat.reshape(self.n_atoms, 3)

    def _set_context_state(self, pos_nm: np.ndarray, H: np.ndarray):
        mm, u = self._mm, self._u
        v1 = mm.Vec3(H[0, 0], H[0, 1], H[0, 2]) * u.nanometer
        v2 = mm.Vec3(H[1, 0], H[1, 1], H[1, 2]) * u.nanometer
        v3 = mm.Vec3(H[2, 0], H[2, 1], H[2, 2]) * u.nanometer
        self.ctx.setPeriodicBoxVectors(v1, v2, v3)
        self.ctx.setPositions(pos_nm)

    def _verify_rotation_once(self, R: np.ndarray, omm_perm_dip_3d: np.ndarray):
        """Self-check vectorized local->lab frame against OpenMM on first frame."""
        if self._verified_rotation:
            return
        self._verified_rotation = True
        my_dip = np.einsum("nij,nj->ni", R, self.dip_local)
        max_err = float(np.max(np.linalg.norm(my_dip - omm_perm_dip_3d, axis=1)))
        if max_err > 1e-4:
            warnings.warn(
                f"AMOEBA local->lab rotation self-check discrepancy: max |dmu| = {max_err:.3e} e*nm "
                "(check if molecules are broken across PBC or if an exotic axis type is used).",
                RuntimeWarning,
                stacklevel=3,
            )

    def evaluate_1d(
        self,
        pos_nm: np.ndarray,
        dimensions_A: np.ndarray,
        ax_idx: int,
        include_quadrupole: bool = True,
    ) -> dict[str, np.ndarray]:
        """Evaluate 1D multipole components along axis ax_idx (0=X, 1=Y, 2=Z).

        Always evaluates induced dipoles on ALL atoms in the system so the full
        dielectric environment is exact; callers may then slice by atom group.

        Returns dict with arrays of shape (N,) in OpenMM units:
            'q'        : e
            'dip_perm' : e * nm   (component along ax_idx)
            'dip_ind'  : e * nm   (component along ax_idx)
            'quad'     : e * nm^2 (Q_{ax,ax} traceless OpenMM convention)
        """
        H, _ = box_matrix_nm_from_dimensions(dimensions_A)
        H_inv = np.linalg.inv(H)
        need_R = (not self.include_induced) or (include_quadrupole and self.has_quadrupoles)
        R = self.compute_rotation_matrices(pos_nm, H, H_inv) if need_R else None

        if self.ctx is not None:
            self._set_context_state(pos_nm, H)
            omm_perm = self.mp.getLabFramePermanentDipoles(self.ctx)
            omm_ind = self.mp.getInducedDipoles(self.ctx)
            if R is not None and not self._verified_rotation:
                self._verify_rotation_once(R, self._extract_vec3_array(omm_perm))
            dip_perm = self._extract_vec3_component(omm_perm, ax_idx)
            dip_ind = self._extract_vec3_component(omm_ind, ax_idx)
        else:
            dip_perm = np.einsum("nj,nj->n", R[:, ax_idx, :], self.dip_local)
            dip_ind = np.zeros(self.n_atoms, dtype=np.float64)

        if include_quadrupole and self.has_quadrupoles:
            row = R[:, ax_idx, :]
            quad_aa = np.einsum("na,nab,nb->n", row, self.quad_local, row)
        else:
            quad_aa = np.zeros(self.n_atoms, dtype=np.float64)

        return {
            "q": self.charges,
            "dip_perm": dip_perm,
            "dip_ind": dip_ind,
            "quad": quad_aa,
        }

    def evaluate_2d(
        self,
        pos_nm: np.ndarray,
        dimensions_A: np.ndarray,
        ax1_idx: int,
        ax2_idx: int,
        include_quadrupole: bool = True,
    ) -> dict[str, np.ndarray]:
        """Evaluate 2D multipole components in the (ax1_idx, ax2_idx) plane.

        Returns dict with arrays of shape (N,) in OpenMM units:
            'q'          : e
            'dip_perm_1', 'dip_perm_2' : e * nm
            'dip_ind_1',  'dip_ind_2'  : e * nm
            'quad_11', 'quad_12', 'quad_22' : e * nm^2
        """
        H, _ = box_matrix_nm_from_dimensions(dimensions_A)
        H_inv = np.linalg.inv(H)
        need_R = (not self.include_induced) or (include_quadrupole and self.has_quadrupoles)
        R = self.compute_rotation_matrices(pos_nm, H, H_inv) if need_R else None

        if self.ctx is not None:
            self._set_context_state(pos_nm, H)
            omm_perm = self._extract_vec3_array(self.mp.getLabFramePermanentDipoles(self.ctx))
            omm_ind = self._extract_vec3_array(self.mp.getInducedDipoles(self.ctx))
            if R is not None and not self._verified_rotation:
                self._verify_rotation_once(R, omm_perm)
            dp1, dp2 = omm_perm[:, ax1_idx], omm_perm[:, ax2_idx]
            di1, di2 = omm_ind[:, ax1_idx], omm_ind[:, ax2_idx]
        else:
            dp1 = np.einsum("nj,nj->n", R[:, ax1_idx, :], self.dip_local)
            dp2 = np.einsum("nj,nj->n", R[:, ax2_idx, :], self.dip_local)
            di1 = np.zeros(self.n_atoms, dtype=np.float64)
            di2 = np.zeros(self.n_atoms, dtype=np.float64)

        if include_quadrupole and self.has_quadrupoles:
            r1 = R[:, ax1_idx, :]
            r2 = R[:, ax2_idx, :]
            q11 = np.einsum("na,nab,nb->n", r1, self.quad_local, r1)
            q12 = np.einsum("na,nab,nb->n", r1, self.quad_local, r2)
            q22 = np.einsum("na,nab,nb->n", r2, self.quad_local, r2)
        else:
            z0 = np.zeros(self.n_atoms, dtype=np.float64)
            q11 = q12 = q22 = z0

        return {
            "q": self.charges,
            "dip_perm_1": dp1,
            "dip_perm_2": dp2,
            "dip_ind_1": di1,
            "dip_ind_2": di2,
            "quad_11": q11,
            "quad_12": q12,
            "quad_22": q22,
        }
