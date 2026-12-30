/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_ENTRY_H
#define RODIN_FREESURFACE_ENTRY_H

#include <Rodin/Alert/Exception.h>
#include <Rodin/Math/Matrix.h>
#include <Rodin/Math/Vector.h>
#include <Rodin/Math/SparseMatrix.h>
#include <fstream>
#include <Eigen/Geometry>
#include <Eigen/Eigenvalues>

namespace FreeSurface
{
  using namespace Rodin;
  using Tensor = Math::FixedSizeMatrix<Real, 3, 3>;
  using Vec = Math::Vector3<Real>;
  using Field = Math::RealMatrix;
  using Sparse = Math::SparseMatrix<Real>;
  using Vector = Math::Vector<Real>;
  using Tet = std::array<Index, 4>;
  using Tri = std::array<Index, 3>;
  using Points = std::vector<Vec>;

  // Length, density and stress units for both phases.
#ifdef RODIN_LYU
  // Keep the original velocity unit for the mesh smoother. The rigid
  // body's measured mass enters separately in Lyu.cpp.
  constexpr Real radius = 0.0035, density = 937, shear = 12300;
#else
  constexpr Real radius = 0.0262, density = 937, shear = 12300;
#endif
  const Real wave = std::sqrt(shear / density);
  constexpr Real rho = 1000 / density, gravity = 9.81 * radius * density / shear;
  // Accuracy of the material/mesh contact solve as a fraction of pitch.
  constexpr Real gapTolerance = 0.001;
  // Test quarter steps including the endpoint to capture reclosures.
  constexpr Index stations = 4;
  constexpr Real tension = 0.072 / (shear * radius);
  const Real viscosity = 0.001 * wave / (shear * radius);

  /// @returns Edge matrix of tetrahedron @p t in coordinates @p x.
  inline Tensor edges(const Points& x, const Tet& t)
  {
    Tensor A;
    for (Index i = 0; i < 3; ++i)
      A.col(i) = x[t[i + 1]] - x[t[0]];
    return A;
  }

  class WaterAudit;

  /// Material connectivity in the ball's P1 numbering.
  struct Body
  {
    std::vector<Tet> cells;
    std::vector<Tri> skin;
  };

  /// Supporting plane at a closest point of the two triangular faces.
  struct Trace
  {
    Tri water, face;
    Vec hat, weight, normal;
    Real offset;

    /// @returns Whether @p other represents the same plane on the two meshes.
    bool coincides(const Trace& other) const;
  };

  /// Contact-line treatment for a triangulated material skin.
  enum class Suction
  {
    Off,
    Probe,
    Sealed,
    Bound
  };

  /**
   * @brief A tetrahedral water domain with a moving triangulated boundary.
   *
   * ## Architecture
   *
   * Move the surface with the water and smooth the interior velocity.
   * Transport across moving dual volumes and repair low-quality stars.
   */
  struct Basin
  {
    WaterAudit* audit = nullptr;
    Real h, g;
    Vec low, high;
    Points x;
    std::vector<Tet> wet;
    std::vector<Tri> surface;
    std::vector<Trace> trace;
    Vector mass;
    IndexSet mobile, held;
    Optional<Vec> obstacle;
    Real repair, couple = 0;
    Index interval = 0;
    const Body* solid = nullptr;
    Field skinStart, end;
    std::ofstream leaks{"faces.csv"}, ledger{"transfer.csv"}, reactions{"cuts.csv"};
    // Without a midpoint donor fraction, use explicit donor subcycles.
    Optional<Real> flux;
    bool integrateFlux = false, materialSurface = false;
    bool minmod = false, tangentCrest = false, recovered = false;
    Real rounding = 1, contraction = 0;
    bool height = true;

    /**
     * Add cuts for the material skin from @p X to end along the trial motion
     * @p u over @p dt. Merge compressive cuts starting at @p firstCut.
     */
    void contact(const Field& u, Real dt, const Field& X, Index firstCut = 0);

    /// Action on the material gap after recomputing the overlap.
    enum class Gap
    {
      Cut,
      Touch,
      Measure,
      Project,
      Record
    };

    /**
     * @returns Maximum face penetration after moving water from @p start to @p y
     * and solid to @p Y over @p fraction of the interval. Use @p action to add
     * cuts, locate touching faces, measure, project or record. Ignore opening
     * constraints before @p firstCut when merging compressive cuts.
     */
    Real mortar(const Points& start, const Points& y, const Field& Y, Real fraction,
      Gap action, Index firstCut = 0);

    /// @returns Largest penetration after moving from @p start. Use @p action to measure, project or record.
    Real check(const Points& start, Gap action);
    Real quality, coverage;
    Index fits;

    /// Repair low-quality cells at the indices in @p bad with @p rings free neighbour rings.
    void remesh(const IndexVector& bad, Index rings = 2);
    Field velocity;
    Real depth, minimum, transfer, defect, torque, shift, contactArea, penetration,
      swept;

    /// Create a tank between @p a and @p b at pitch @p spacing, with @p seed for grading perturbations and @p cavity for the free pulse.
    Basin(Real spacing, Vec a, Vec b, Index seed, bool cavity, Real length = 0,
      Real vertical = 0, Real layer = 0);

    /// End of a uniform rigid-shot strip, zero for the original grading.
    Real corridor;

    /// Radius of the initially uniform transverse strip in the graded tank.
    static constexpr Real strip = 1.2;

    /// Reflect a vertical rigid test in x as well as y, constraining recoil to z.
    bool quadrant = false;

    /// Grade both horizontal directions on a stationary vertical-entry tank.
    bool gradedTank = false;

    /// Account for the intended tetrahedron shape of the initial columns.
    bool referenceShape = false;

    /// Optional tangential relaxation to the original surface columns.
    const Points* columns = nullptr;
    Real speedScale = 0;
    bool layered = false;
    bool stick = false; ///< Clamp the outer side and floor for the wall check.
    Real subscale = 1; ///< Weight of pressure-gradient variance and its mass flux.
    Real rigidCut = 1.e-4; ///< Add rigid supporting planes beyond this fraction of h.
    Index rigidStations = stations; ///< Interior and endpoint samples per rigid step.
    bool tangentialRepair =
      false; ///< Restrict surface quality corrections to tangents.
    Real waterViscosity = viscosity, surfaceTension = tension;
    bool quadraticDiffusion =
      false; ///< Limit diffusion with the squared gradient defect.
    bool surfaceRepair = false; ///< Use the current water tangent in quality sweeps.
    bool followFront = false; ///< Concentrate mobile columns ahead of the pole.
    bool movingRetreat = false; ///< Backtrack mesh motion relative to the moving ball.
    bool meridian = false; ///< Slide mesh vertices along steep water faces.
    Vec travel = Vec::Zero(); ///< Accepted rigid translation over the current interval.

    friend class Steel;

    /**
     * Advance for @p dt using the pressure correction @p pressure and its continuous gradient @p gradient.
     * Remove any @p excess projection work left over after mixing.
     */
    void move(Real dt, const Vector& pressure, const Field& gradient, Real excess);

    /// Add separating planes for submerged triangles along a step @p dt with trial speeds @p u, sphere centre @p centre and velocity @p U.
    void sweep(const Field& u, Real dt, Vec centre, Vec U);

    /// Write the two fitted surfaces at @p step for solid @p body at @p X.
    void save(Index step, const Body& body, const Field& X) const;

    /// @returns Water kinetic energy of @p u on the fitted grid.
    Real kinetic(const Field& u) const
    {
      return u.colwise().squaredNorm().dot(mass) / 2;
    }

    /// @returns Whether component @p j is fixed at node @p i.
    bool fixed(Index i, Index j) const
    {
      if (stick && (x[i].y() == high.y() || x[i].z() == low.z()))
        return true;
      return x[i][j] == low[j] || (j != 2 && x[i][j] == high[j]);
    }

    /// @returns First mass moment.
    Vec moment() const;

    /// @returns Angular momentum about the y axis.
    Real angular() const;

    private:
      IndexSet crossings() const;
      void measure();
      void balance(const Vec& impulse, Real spin, Real budget);
  };

  /// Limit the symmetric edge weights @p weight using the stars of @p wet at @p x and velocity @p u.
  void limit(
    Sparse& weight, const std::vector<Tet>& wet, const Points& x, const Field& u);

  /// Weight edge dissipation in @p weight by the unresolved velocity jump of @p u on @p wet at @p x.
  void recover(
    Sparse& weight, const std::vector<Tet>& wet, const Points& x, const Field& u);

  /// Stop if a non-neighbouring triangle of @p ball is pierced at @p X.
  void checkSkin(const Body& ball, const Field& X);
}

#endif
