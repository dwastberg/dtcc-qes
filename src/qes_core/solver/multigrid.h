// SPDX-License-Identifier: GPL-3.0-only
#pragma once

#include "solver.h"
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace dtcc_qes::solver {

struct MGCGConfig {
  double tolerance = 1e-5;
  int max_iterations = 500;
  StopRule stop_rule = StopRule::VelocityEstimate;
  double reference_speed = 0.0;
  double velocity_tolerance = 1e-3;
  // Free the per-solve vectors (about 17 B/cell) when the solve ends, keeping only the
  // geometry hierarchy; the next solve allocates them again. For workers that hold a
  // solver between conditions (comfort planes). Results are unchanged.
  bool release_iterates = false;
};

struct MGCGReport {
  SolveDiagnostics diagnostics;
  Termination termination = Termination::None;
  double relative_residual = 0.0;
  double final_face_change = 0.0;
  double rhs_seconds = 0.0;
  double sweeps_seconds = 0.0;
  double finalization_seconds = 0.0;
  int levels = 0;
  std::optional<EstimateReport> estimate;
};

// MGCG stops at the arithmetic floor when the recursive residual is at most this
// many machine epsilons (of the solver precision) times the RHS norm. The CG steps
// still to come could then change A x by no more than that residual, which is
// below the rounding of A x itself, so they cannot improve mass conservation.
inline constexpr double mgcg_floor_residual = 8;

// p.Ap, r.z and the CG ratios are positive for the SPD operator and the symmetric
// V-cycle. A non-finite or non-positive value is numerical breakdown, never a
// stop: this throws qes::RuntimeError naming the quantity and the iteration.
void require_positive_cg_scalar(const char *name, double value, int iteration);

// Anisotropy-aware geometric multigrid-preconditioned conjugate gradient solver
// for the volume-scaled symmetric positive definite QES pressure Poisson system.
// Hierarchy is built once per geometry (PoissonOperator + solid mask) and reused
// across wind directions/conditions.
template<class Real>
class MGCGSolver {
public:
  MGCGSolver(const PoissonOperator &op, const std::vector<int> &solid_flags);
  MGCGSolver(const MGCGSolver &) = delete;
  MGCGSolver &operator=(const MGCGSolver &) = delete;

  MGCGReport solve(ConditionInputs input, const MGCGConfig &config,
                   std::optional<FaceDestination> faces,
                   std::optional<CenteredDestination> centered = std::nullopt,
                   MassDiagnostics *final_mass = nullptr,
                   std::atomic<int> *completed_sweeps = nullptr,
                   LayerRange centered_layers = {0, -1});

  int num_levels() const { return static_cast<int>(coarse_.size()) + 1; }
  std::size_t workspace_bytes() const;

private:
  struct CoarseLevel {
    int nx = 0, ny = 0, nz = 0;
    int sx = 1, sy = 1, sz = 1; // Coarsening factors from previous level to this level.
    // Symmetric 7-point conductances (e: +x, n: +y, u: +z) and diagonal / inverse diagonal.
    std::vector<Real> ce, cn, cu, diag, inv_diag;
    // Scratch buffers (padded with +/- plane halo of zeros for branchless stencil access).
    std::vector<Real> b, x;
    std::size_t pad = 0;
  };

  const PoissonOperator &operator_;
  const qes::Domain &domain_;
  int nx0_ = 0, ny0_ = 0, nz0_ = 0;
  std::size_t pad0_ = 0;
  bool compact_fine_ = false;

  // Fine level compact representation (when operator_.compact()):
  // mask_full_: 6-bit mask of all active faces (including open Dirichlet boundary faces;
  //             bit 5 cleared at iz == 0 for ground Neumann mirror).
  // mask_nbr_:  6-bit mask of active in-domain fluid neighbors only.
  std::vector<std::uint8_t> mask_full_;
  std::vector<std::uint8_t> mask_nbr_;
  std::vector<Real> kx_, ky_, ku_, kd_;
  std::vector<Real> diag_tbl_, inv_diag_tbl_;
  std::vector<Real> dz_scale_; // Volume scaling factor dz_array[k] for iz = k - 1.

  // Fine level explicit fallback (only used if !operator_.compact()).
  std::vector<Real> fe_, fn_, fu_, fdiag_, finv_diag_;

  // Coarse levels l = 1 .. L-1 (cell-centered FV Galerkin hierarchy).
  std::vector<CoarseLevel> coarse_;

  // Fine PCG workspace vectors (padded with +/- pad0_ zeros).
  // z_ap_ is shared between Ap (SpMV) and z (preconditioned residual).
  std::vector<Real> x_, r_, p_, z_ap_;
  // One partial sum per fine row (iy, iz), added in row order, so that inner
  // products, and with them the iterates, do not depend on the thread team.
  mutable std::vector<double> row_partials_;
  double ordered_row_sum() const;

  dtcc_qes::ResourceAccount resources_{dtcc_qes::ResourceKind::Workspace};

  void build_hierarchy(const std::vector<int> &solid_flags);
  void allocate_iterates();
  void release_iterates(bool keep_x);
  double apply_A0_dot(const Real *x_in, Real *y_out) const;
  void smooth0(int color, const Real *b_in, Real *x_io) const;
  double smooth0_dot(int color, const Real *b_in, Real *x_io) const;

  void smooth_coarse(int l, int color, const Real *b_in, Real *x_io) const;
  void restrict_from_fine(const Real *x_fine, Real *b_coarse) const;
  void prolongate_to_fine(const Real *x_coarse, Real *x_fine) const;
  void restrict_coarse(int l, const Real *x_fine, Real *b_coarse) const;
  void prolongate_coarse(int l, const Real *x_coarse, Real *x_fine) const;
  double vcycle0_rz();
  void vcycle_coarse(int ci);

  void build_rhs(const ConditionInputs &input);
  double max_face_step(const ConditionInputs &input, const Real *p_vec, double alpha) const;
  template<bool Compact>
  void finalize_impl(const ConditionInputs &input, std::optional<FaceDestination> faces,
                     std::optional<CenteredDestination> centered, MassDiagnostics *final_mass,
                     LayerRange centered_layers) const;
};

extern template class MGCGSolver<float>;
extern template class MGCGSolver<double>;

} // namespace dtcc_qes::solver
