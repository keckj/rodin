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
  constexpr Real radius = 0.0262, density = 937, shear = 12300;
  const Real wave = std::sqrt(shear / density);
  constexpr Real rho = 1000 / density, gravity = 9.81 * radius * density / shear;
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

  /// Material connectivity in the ball's P1 numbering.
  struct Body
  {
    std::vector<Tet> cells;
    std::vector<Tri> skin;
  };

  struct Trace
  {
    Index node, i, j;
    Real r;
    Vec normal;

    /// @returns Material trace of @p v at the cut.
    Vec operator()(const Field& v) const
    {
      return (1 - r) * v.col(i) + r * v.col(j);
    }
  };

  class Columns;

  /**
   * @brief A water mesh clipped from the graded exterior of an intact ball.
   *
   * ## Architecture
   *
   * Move wet sites with the water and preserve their nodal data across
   * changes of connectivity. Transport new sites by characteristics.
   * Correct volume on the uncut grid, then split crossing edges in global
   * order. The two sides of the skin carry independent velocities.
   */
  struct Basin
  {
    // Q3a volume and energy allowances in solver units.
    static constexpr Real tolerance = 1.e-13 / (radius * radius * radius);
    static constexpr Real allowance = 1.e-11 / (shear * radius * radius * radius);

    const Body& body;
    Real h, film;
    Vec low, high;
    Points x, anchor;
    std::vector<Tet> background, wet, dry;
    std::vector<Tri> surface, contact;
    std::vector<Trace> trace, cuts;

    /// Write film frame @p step with material velocities @p V and maximum principal stretches @p stretch.
    void save(Index step, const Field& V, const Vector& stretch) const;
    Vector phi, mass;
    Field velocity;
    Real volume, shift, minimum, area, depth, width, scale, raw, transfer;
    Real unresolved = 0; ///< Vertical volume moment pending a nonflat free surface.
    Index fits;

    /// Initialize with @p solid, positions @p X, pitch @p spacing, wetting distance @p offset and box corners @p a and @p b.
    Basin(const Body& solid, const Field& X, Real spacing, Real offset, Vec a, Vec b);

    /// Advance through @p dt to material coordinates @p X, using a common mass flux when @p conservative.
    void move(const Field& X, Real dt, bool conservative);

    /// @returns Water kinetic energy of @p u on the fitted grid.
    Real kinetic(const Field& u) const
    {
      return u.colwise().squaredNorm().dot(mass) / 2;
    }

    private:
      /// @returns Old indices of sites retained around the first @p n material nodes, excluding @p omit on a retry.
      IndexMap<Index> generate(Index n, Points omit = {});
      /// Refit the water to the volume or to the transported mass in @p flux.
      void cut(const Columns* flux = nullptr);
  };

  /// Stop if a non-neighbouring triangle of @p ball is pierced at @p X.
  void checkSkin(const Body& ball, const Field& X);
}

#endif
