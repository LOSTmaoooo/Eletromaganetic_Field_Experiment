"""3D Tetrahedral + Thin-Shell Surface Reduced-Potential Finite Element Solver.

Implements the exact variational weak formulation used by COMSOL Multiphysics AC/DC
(`Magnetic Fields, No Currents` / `mfnc` with `Reduced Field` formulation):

    int_Omega mu_r * grad(phi) . grad(w) dV
  + int_Gamma_s (mu_r_s - 1) * d_s * grad_t(phi) . grad_t(w) dS
  = int_Omega (mu_r - 1) * B0(r) . grad(w) dV
  + int_Gamma_s (mu_r_s - 1) * d_s * B0(r) . grad_t(w) dS

where `phi` is the scaled reduced magnetic scalar potential (in nT*m) such that in the
exterior water/air domain (mu_r = 1), the induced magnetic anomaly is directly:
    dB(r) = -grad(phi(r))   [in nT].

Supported 3D body-fitted mesh & physics modes:
1. `confocal_volume` : 3D volume tetrahedral layers inside the exact confocal shell
                       xi_1 <= xi <= xi_2 (zero thin-shell approximation).
2. `shielding_bc`    : 3D exterior/interior tetrahedral mesh coupled with 2D triangulated
                       thin-shell Magnetic Shielding boundary condition of uniform thickness d.
3. `submarine_sail`  : Uniform-thickness spheroidal hull + 3D dorsal ferromagnetic Sail
                       (conning tower superstructure).
4. Arbitrary spatially varying background field `b0_callable(pts)` (e.g., 3D Biot-Savart
   geomagnetic simulation coil array).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, Optional, Tuple
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


# Standard 6-tetrahedron Kuhn subdivision of a unit cube [0,1]^3 sharing main diagonal (0 -> 7).
# Local cube vertex bitmask index: v = 4*di + 2*dj + dk  (di, dj, dk in {0, 1}).
_KUHN_TETS = np.array(
    [
        [0, 4, 6, 7],
        [0, 4, 7, 5],
        [0, 2, 6, 7],
        [0, 2, 7, 3],
        [0, 1, 5, 7],
        [0, 1, 7, 3],
    ],
    dtype=np.int32,
)


@dataclass
class SailConfig:
    """Geometric & equivalent ferromagnetic parameters of a submarine dorsal Sail (围壳)."""

    x_min_m: float = 6.0
    x_max_m: float = 15.0
    half_width_y_m: float = 1.35
    top_z_m: float = -7.8          # Negative z is upward (dorsal) in NED ship coordinates
    wall_thickness_m: float = 0.03
    steel_fill_fraction: float = 0.055  # Equivalent steel volume fraction of hollow plated sail


@dataclass
class FEM3DResult:
    """Solved 3D Finite Element magnetostatic state with superconvergent field interpolator."""

    nodes_xyz: np.ndarray          # (N_nodes, 3)
    tets: np.ndarray               # (N_tets, 4)
    tet_mu_r: np.ndarray           # (N_tets,)
    potential_phi: np.ndarray      # (N_nodes,) scaled reduced scalar potential (nT*m)
    nodal_exterior_db: np.ndarray  # (N_nodes, 3) volume-weighted exterior recovered dB (nT)
    focal_distance_f: float
    xi_grid: np.ndarray
    eta_grid: np.ndarray
    phi_grid: np.ndarray
    grid_node_ids: np.ndarray      # (N_xi, N_eta, N_phi) -> global node index
    cg_iterations: int
    dof_count: int

    def evaluate_exterior_field(self, query_xyz: np.ndarray) -> np.ndarray:
        """Interpolate induced magnetic anomaly dB (nT) at arbitrary exterior points (M, 3)."""
        pts = np.atleast_2d(query_xyz).astype(float)
        f = self.focal_distance_f
        x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
        rho_sq = y**2 + z**2
        r1 = np.sqrt((x + f) ** 2 + rho_sq)
        r2 = np.sqrt((x - f) ** 2 + rho_sq)

        xi_q = np.maximum((r1 + r2) / (2.0 * f), 1.0)
        eta_q = np.clip((r1 - r2) / (2.0 * f), -1.0, 1.0)
        phi_q = np.mod(np.arctan2(z, y), 2.0 * np.pi)

        n_xi = len(self.xi_grid) - 1
        n_eta = len(self.eta_grid) - 1
        n_phi = len(self.phi_grid)

        i_base = np.clip(np.searchsorted(self.xi_grid, xi_q) - 1, 0, n_xi - 1)
        j_base = np.clip(np.searchsorted(self.eta_grid, eta_q) - 1, 0, n_eta - 1)
        k_base = np.clip(np.searchsorted(self.phi_grid, phi_q) - 1, 0, n_phi - 1)

        out_db = np.zeros_like(pts, dtype=float)

        for m in range(len(pts)):
            p = pts[m]
            best_min_bary = -1e9
            best_val = None

            # Search target cell and immediate neighbors (handles curved spheroidal chord offset)
            for di in (0, -1, 1):
                ii = i_base[m] + di
                if ii < 0 or ii >= n_xi:
                    continue
                for dj in (0, -1, 1):
                    jj = j_base[m] + dj
                    if jj < 0 or jj >= n_eta:
                        continue
                    for dk in (0, -1, 1):
                        kk = (k_base[m] + dk) % n_phi
                        kk_next = (kk + 1) % n_phi

                        cube_ids = np.array(
                            [
                                self.grid_node_ids[ii, jj, kk],
                                self.grid_node_ids[ii, jj, kk_next],
                                self.grid_node_ids[ii, jj + 1, kk],
                                self.grid_node_ids[ii, jj + 1, kk_next],
                                self.grid_node_ids[ii + 1, jj, kk],
                                self.grid_node_ids[ii + 1, jj, kk_next],
                                self.grid_node_ids[ii + 1, jj + 1, kk],
                                self.grid_node_ids[ii + 1, jj + 1, kk_next],
                            ],
                            dtype=np.int32,
                        )

                        for kt in range(6):
                            v_ids = cube_ids[_KUHN_TETS[kt]]
                            if (
                                v_ids[0] == v_ids[1]
                                or v_ids[0] == v_ids[2]
                                or v_ids[0] == v_ids[3]
                                or v_ids[1] == v_ids[2]
                                or v_ids[1] == v_ids[3]
                                or v_ids[2] == v_ids[3]
                            ):
                                continue
                            v_coords = self.nodes_xyz[v_ids]
                            j_mat = (v_coords[1:] - v_coords[0]).T
                            det_j = np.linalg.det(j_mat)
                            if abs(det_j) < 1e-13:
                                continue
                            lam_123 = np.linalg.solve(j_mat, p - v_coords[0])
                            bary = np.array(
                                [1.0 - np.sum(lam_123), lam_123[0], lam_123[1], lam_123[2]]
                            )
                            min_b = float(np.min(bary))
                            if min_b >= -1e-7:
                                best_val = bary @ self.nodal_exterior_db[v_ids]
                                best_min_bary = 1.0
                                break
                            if min_b > best_min_bary:
                                best_min_bary = min_b
                                best_val = bary @ self.nodal_exterior_db[v_ids]
                        if best_min_bary >= 0.5:
                            break
                    if best_min_bary >= 0.5:
                        break
                if best_min_bary >= 0.5:
                    break

            if best_val is not None:
                out_db[m] = best_val
        return out_db


def _build_spheroidal_radial_grid(
    f: float,
    xi_inner: float,
    xi_outer: float,
    mode: str,
    r_max_m: float,
    n_cav: int,
    n_shell: int,
    n_ext: int,
) -> Tuple[np.ndarray, int, int]:
    """Construct graded radial coordinate array xi_grid with exact shell interface nodes."""
    xi_max = max(r_max_m / f, xi_outer * 6.0)

    if mode == "confocal_volume":
        xi_cav = np.linspace(1.0, xi_inner, n_cav + 1)
        xi_sh = np.linspace(xi_inner, xi_outer, n_shell + 1)[1:]
        idx_inner = n_cav
        idx_outer = n_cav + n_shell
        xi_start = xi_outer
    else:
        xi_cav = np.linspace(1.0, xi_outer, n_cav + 1)
        xi_sh = np.array([], dtype=float)
        idx_inner = n_cav
        idx_outer = n_cav
        xi_start = xi_outer

    # Smooth stretched radial spacing outside xi_outer: fine near hull & survey depth, geometric to xi_max
    s = np.linspace(0.0, 1.0, n_ext + 1)[1:]
    # Blended cubic + exponential grading keeps cells fine around z = 9 m .. 20 m
    xi_near_span = min(3.5 * (xi_outer - 1.0) + 0.08, 0.25 * (xi_max - xi_start))
    xi_ext = xi_start + xi_near_span * s + (xi_max - xi_start - xi_near_span) * (s**3.2)

    xi_grid = np.concatenate([xi_cav, xi_sh, xi_ext])
    return xi_grid, idx_inner, idx_outer


class ReducedPotentialFEM3DSolver:
    """3D Finite Element Magnetostatic Solver for Submarine Spheroidal & Extended Hulls."""

    def __init__(
        self,
        outer_semi_major_a2: float,
        outer_semi_minor_b2: float,
        thickness_d: float,
        relative_permeability: float,
        n_eta: int = 44,
        n_phi: int = 36,
        n_cav: int = 6,
        n_shell: int = 2,
        n_ext: int = 24,
        r_max_m: float = 320.0,
    ) -> None:
        if outer_semi_major_a2 <= outer_semi_minor_b2:
            # Allow near-spherical benchmark by nudging semi-major axis by 0.02%
            outer_semi_major_a2 = outer_semi_minor_b2 * 1.0002
        self.a2 = float(outer_semi_major_a2)
        self.b2 = float(outer_semi_minor_b2)
        self.d = float(thickness_d)
        self.mu_r = float(relative_permeability)

        self.f = float(np.sqrt(self.a2**2 - self.b2**2))
        self.b1 = self.b2 - self.d
        self.a1 = float(np.sqrt(self.f**2 + self.b1**2))
        self.xi_1 = self.a1 / self.f
        self.xi_2 = self.a2 / self.f

        self.n_eta = int(n_eta)
        self.n_phi = int(n_phi)
        self.n_cav = int(n_cav)
        self.n_shell = int(n_shell)
        self.n_ext = int(n_ext)
        self.r_max_m = float(r_max_m)

    def solve(
        self,
        b0_field: np.ndarray | Callable[[np.ndarray], np.ndarray],
        mode: str = "confocal_volume",
        sail_config: Optional[SailConfig] = None,
        cg_tol: float = 1e-10,
    ) -> FEM3DResult:
        """Assemble and solve the 3D magnetostatic FEM variational problem.

        Parameters
        ----------
        b0_field : np.ndarray of shape (3,) or callable(pts_N3) -> B0_N3 in nT.
        mode : 'confocal_volume' | 'shielding_bc' | 'submarine_sail'
        sail_config : Optional SailConfig when mode == 'submarine_sail'.
        """
        if mode not in ("confocal_volume", "shielding_bc", "submarine_sail"):
            raise ValueError(f"Unsupported FEM mode: {mode}")

        xi_grid, idx_inner, idx_outer = _build_spheroidal_radial_grid(
            f=self.f,
            xi_inner=self.xi_1,
            xi_outer=self.xi_2,
            mode=mode,
            r_max_m=self.r_max_m,
            n_cav=self.n_cav,
            n_shell=self.n_shell,
            n_ext=self.n_ext,
        )
        # Cosine-clustered eta grid refines bow/stern curvature near eta = +/- 1
        theta_eta = np.linspace(np.pi, 0.0, self.n_eta + 1)
        eta_grid = np.cos(theta_eta)
        phi_grid = np.linspace(0.0, 2.0 * np.pi, self.n_phi, endpoint=False)

        n_xi_pts = len(xi_grid)
        n_eta_pts = len(eta_grid)
        n_phi_pts = len(phi_grid)

        # 1. Assign unique global 3D node IDs (collapsing focal segment xi=1 and poles eta=+/-1)
        grid_node_ids = np.empty((n_xi_pts, n_eta_pts, n_phi_pts), dtype=np.int32)
        coords_list = []
        next_id = 0

        for i, xv in enumerate(xi_grid):
            if i == 0 and abs(xv - 1.0) < 1e-14:
                # Focal line segment: independent of phi
                for j, ev in enumerate(eta_grid):
                    coords_list.append([self.f * ev, 0.0, 0.0])
                    grid_node_ids[i, j, :] = next_id
                    next_id += 1
            else:
                rad_factor = self.f * np.sqrt(max(xv**2 - 1.0, 0.0))
                for j, ev in enumerate(eta_grid):
                    if j == 0 or j == n_eta_pts - 1:
                        # Aft or bow pole: independent of phi
                        coords_list.append([self.f * xv * ev, 0.0, 0.0])
                        grid_node_ids[i, j, :] = next_id
                        next_id += 1
                    else:
                        rho = rad_factor * np.sqrt(max(1.0 - ev**2, 0.0))
                        x_coord = self.f * xv * ev
                        for k, pv in enumerate(phi_grid):
                            coords_list.append([x_coord, rho * np.cos(pv), rho * np.sin(pv)])
                            grid_node_ids[i, j, k] = next_id
                            next_id += 1

        nodes_xyz = np.array(coords_list, dtype=float)
        n_nodes = len(nodes_xyz)

        # 2. Vectorized generation of conforming 3D Kuhn tetrahedra across all hexahedral cells
        ii, jj, kk = np.meshgrid(
            np.arange(n_xi_pts - 1),
            np.arange(n_eta_pts - 1),
            np.arange(n_phi_pts),
            indexing="ij",
        )
        ii_f = ii.ravel()
        jj_f = jj.ravel()
        kk_f = kk.ravel()
        kk_next = (kk_f + 1) % n_phi_pts

        hex_nodes = np.column_stack(
            [
                grid_node_ids[ii_f, jj_f, kk_f],
                grid_node_ids[ii_f, jj_f, kk_next],
                grid_node_ids[ii_f, jj_f + 1, kk_f],
                grid_node_ids[ii_f, jj_f + 1, kk_next],
                grid_node_ids[ii_f + 1, jj_f, kk_f],
                grid_node_ids[ii_f + 1, jj_f, kk_next],
                grid_node_ids[ii_f + 1, jj_f + 1, kk_f],
                grid_node_ids[ii_f + 1, jj_f + 1, kk_next],
            ]
        )

        # Expand each hexahedron into 6 Kuhn tetrahedra
        all_tets = hex_nodes[:, _KUHN_TETS].reshape(-1, 4)
        tet_radial_layer = np.repeat(ii_f, 6)

        # Filter out degenerate tetrahedra (where collapsed pole/focal edges merge vertices)
        v_sorted = np.sort(all_tets, axis=1)
        non_deg = (
            (v_sorted[:, 0] != v_sorted[:, 1])
            & (v_sorted[:, 1] != v_sorted[:, 2])
            & (v_sorted[:, 2] != v_sorted[:, 3])
        )
        tets = all_tets[non_deg]
        tet_layer = tet_radial_layer[non_deg]

        # Compute element Jacobians, volumes, and P1 basis gradients
        p0 = nodes_xyz[tets[:, 0]]
        j_mats = np.stack(
            [
                nodes_xyz[tets[:, 1]] - p0,
                nodes_xyz[tets[:, 2]] - p0,
                nodes_xyz[tets[:, 3]] - p0,
            ],
            axis=-1,
        )  # (N_tets, 3, 3) where columns are x_k - x_0
        dets = np.linalg.det(j_mats)
        valid_vol = np.abs(dets) > 1e-13
        tets = tets[valid_vol]
        tet_layer = tet_layer[valid_vol]
        j_mats = j_mats[valid_vol]
        dets = dets[valid_vol]

        vols = np.abs(dets) / 6.0
        inv_j = np.linalg.inv(j_mats)  # Rows of inv_j[e] are grad(N_1)^T, grad(N_2)^T, grad(N_3)^T
        grad_n123 = inv_j              # (N_tets, 3_basis, 3_xyz)
        grad_n0 = -np.sum(grad_n123, axis=1, keepdims=True)
        grads = np.concatenate([grad_n0, grad_n123], axis=1)  # (N_tets, 4, 3)

        # Assign element relative permeability mu_r
        tet_mu_r = np.ones(len(tets), dtype=float)
        if mode == "confocal_volume":
            in_shell = (tet_layer >= idx_inner) & (tet_layer < idx_outer)
            tet_mu_r[in_shell] = self.mu_r

        tet_centroids = np.mean(nodes_xyz[tets], axis=1)
        if mode == "submarine_sail":
            sc = sail_config or SailConfig()
            in_sail = (
                (tet_layer >= idx_outer)
                & (tet_centroids[:, 0] >= sc.x_min_m)
                & (tet_centroids[:, 0] <= sc.x_max_m)
                & (np.abs(tet_centroids[:, 1]) <= sc.half_width_y_m)
                & (tet_centroids[:, 2] <= 0.0)
                & (tet_centroids[:, 2] >= sc.top_z_m)
            )
            mu_sail_eff = 1.0 + (self.mu_r - 1.0) * sc.steel_fill_fraction
            tet_mu_r[in_sail] = mu_sail_eff

        # Evaluate background geomagnetic field B0 at element centroids
        if callable(b0_field):
            b0_tets = b0_field(tet_centroids)
        else:
            b0_vec = np.asarray(b0_field, dtype=float).reshape(1, 3)
            b0_tets = np.broadcast_to(b0_vec, tet_centroids.shape)

        # 3. Assemble 3D volume stiffness matrix K and RHS load vector F
        # Local 4x4 stiffness: K_e[a, b] = mu_r_e * V_e * (grad_a . grad_b)
        g_dot_g = np.einsum("eai,ebi->eab", grads, grads)
        k_local = (tet_mu_r * vols)[:, None, None] * g_dot_g

        rows_3d = np.repeat(tets, 4, axis=1).ravel()
        cols_3d = np.tile(tets, (1, 4)).ravel()
        vals_3d = k_local.ravel()

        # Volume RHS: F_e[a] = (mu_r_e - 1) * V_e * (B0_e . grad_a)
        rhs = np.zeros(n_nodes, dtype=float)
        ferro_mask = tet_mu_r > 1.0 + 1e-12
        if np.any(ferro_mask):
            b0_dot_g = np.einsum("ei,eai->ea", b0_tets[ferro_mask], grads[ferro_mask])
            f_local = ((tet_mu_r[ferro_mask] - 1.0) * vols[ferro_mask])[:, None] * b0_dot_g
            np.add.at(rhs, tets[ferro_mask], f_local)

        # 4. Assemble 2D Thin-Shell Magnetic Shielding BC on xi = xi_2 (for shielding_bc & submarine_sail)
        if mode in ("shielding_bc", "submarine_sail") and self.d > 0.0 and self.mu_r > 1.0:
            jj_s, kk_s = np.meshgrid(
                np.arange(n_eta_pts - 1),
                np.arange(n_phi_pts),
                indexing="ij",
            )
            jj_sf = jj_s.ravel()
            kk_sf = kk_s.ravel()
            kk_snext = (kk_sf + 1) % n_phi_pts

            q00 = grid_node_ids[idx_outer, jj_sf, kk_sf]
            q01 = grid_node_ids[idx_outer, jj_sf, kk_snext]
            q10 = grid_node_ids[idx_outer, jj_sf + 1, kk_sf]
            q11 = grid_node_ids[idx_outer, jj_sf + 1, kk_snext]

            # Split each surface quad consistently with Kuhn diagonal (q00 -> q11)
            tris_raw = np.vstack(
                [
                    np.column_stack([q00, q10, q11]),
                    np.column_stack([q00, q11, q01]),
                ]
            )
            ts = np.sort(tris_raw, axis=1)
            valid_tri = (ts[:, 0] != ts[:, 1]) & (ts[:, 1] != ts[:, 2])
            tris = tris_raw[valid_tri]

            t0 = nodes_xyz[tris[:, 0]]
            e1 = nodes_xyz[tris[:, 1]] - t0
            e2 = nodes_xyz[tris[:, 2]] - t0
            n_vec = np.cross(e1, e2)
            norm_n = np.linalg.norm(n_vec, axis=1)
            ok_area = norm_n > 1e-13
            tris = tris[ok_area]
            t0, e1, e2 = t0[ok_area], e1[ok_area], e2[ok_area]
            n_vec, norm_n = n_vec[ok_area], norm_n[ok_area]

            areas = 0.5 * norm_n
            n_hat = n_vec / norm_n[:, None]

            grad_t1 = np.cross(e2, n_hat) / (2.0 * areas[:, None])
            grad_t2 = np.cross(n_hat, e1) / (2.0 * areas[:, None])
            grad_t0 = -(grad_t1 + grad_t2)
            grads_t = np.stack([grad_t0, grad_t1, grad_t2], axis=1)  # (N_tris, 3, 3)

            sheet_factor = (self.mu_r - 1.0) * self.d * areas
            gt_dot_gt = np.einsum("tai,tbi->tab", grads_t, grads_t)
            k_surf = sheet_factor[:, None, None] * gt_dot_gt

            rows_2d = np.repeat(tris, 3, axis=1).ravel()
            cols_2d = np.tile(tris, (1, 3)).ravel()
            vals_2d = k_surf.ravel()

            rows_3d = np.concatenate([rows_3d, rows_2d])
            cols_3d = np.concatenate([cols_3d, cols_2d])
            vals_3d = np.concatenate([vals_3d, vals_2d])

            tri_centroids = np.mean(nodes_xyz[tris], axis=1)
            if callable(b0_field):
                b0_tris = b0_field(tri_centroids)
            else:
                b0_tris = np.broadcast_to(
                    np.asarray(b0_field, dtype=float).reshape(1, 3),
                    tri_centroids.shape,
                )
            b0_dot_gt = np.einsum("ti,tai->ta", b0_tris, grads_t)
            f_surf = sheet_factor[:, None] * b0_dot_gt
            np.add.at(rhs, tris, f_surf)

        k_mat = sp.coo_matrix((vals_3d, (rows_3d, cols_3d)), shape=(n_nodes, n_nodes)).tocsr()

        # 5. Apply homogeneous Dirichlet BC (phi = 0) on outer far-field boundary shell
        outer_bc_nodes = np.unique(grid_node_ids[-1, :, :].ravel())
        is_bc = np.zeros(n_nodes, dtype=bool)
        is_bc[outer_bc_nodes] = True
        free_dofs = np.flatnonzero(~is_bc)

        k_free = k_mat[free_dofs][:, free_dofs]
        rhs_free = rhs[free_dofs]

        # Fast Jacobi-preconditioned Conjugate Gradient solver for SPD magnetostatic matrix
        diag_k = k_free.diagonal()
        m_precond = sp.diags(1.0 / np.maximum(diag_k, 1e-18))
        cg_iters = [0]

        def _cb(_xk: np.ndarray) -> None:
            cg_iters[0] += 1

        phi_free, info = spla.cg(
            k_free,
            rhs_free,
            rtol=max(cg_tol, 1e-7),
            atol=0.0,
            maxiter=10000,
            M=m_precond,
            callback=_cb,
        )
        if info != 0:
            raise RuntimeError(f"3D FEM Conjugate Gradient did not converge (info={info}).")
        iters_used = cg_iters[0]

        phi_full = np.zeros(n_nodes, dtype=float)
        phi_full[free_dofs] = phi_free

        # 6. Superconvergent exterior nodal flux recovery: dB = -grad(phi) over exterior water elements
        ext_mask = (tet_layer >= idx_outer) & (tet_mu_r <= 1.0 + 1e-9)
        tets_ext = tets[ext_mask]
        grads_ext = grads[ext_mask]
        vols_ext = vols[ext_mask]

        phi_ext_nodes = phi_full[tets_ext]  # (N_ext_tets, 4)
        db_elem = -np.einsum("ea,eai->ei", phi_ext_nodes, grads_ext)  # (N_ext_tets, 3)

        nodal_db_num = np.zeros((n_nodes, 3), dtype=float)
        nodal_vol_den = np.zeros(n_nodes, dtype=float)
        weighted_db = db_elem * vols_ext[:, None]
        for corner in range(4):
            np.add.at(nodal_db_num, tets_ext[:, corner], weighted_db)
            np.add.at(nodal_vol_den, tets_ext[:, corner], vols_ext)

        valid_nodes = nodal_vol_den > 0.0
        nodal_exterior_db = np.zeros((n_nodes, 3), dtype=float)
        nodal_exterior_db[valid_nodes] = (
            nodal_db_num[valid_nodes] / nodal_vol_den[valid_nodes, None]
        )

        return FEM3DResult(
            nodes_xyz=nodes_xyz,
            tets=tets,
            tet_mu_r=tet_mu_r,
            potential_phi=phi_full,
            nodal_exterior_db=nodal_exterior_db,
            focal_distance_f=self.f,
            xi_grid=xi_grid,
            eta_grid=eta_grid,
            phi_grid=phi_grid,
            grid_node_ids=grid_node_ids,
            cg_iterations=iters_used,
            dof_count=len(free_dofs),
        )
