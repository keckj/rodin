/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Material.h"
#include "Shell.h"
#include "../S2/Power.h"
#include <Eigen/QR>

namespace Entry
{
  using FreeSurface::Field;
  using FreeSurface::Tensor;
  using FreeSurface::Vector;

  /**
   * @brief Pressure and film coupling to a moving finite element surface.
   *
   * ## Architecture
   *
   * The transfer subtracts centre translation and uses the adjoint
   * load on the solid. Each trial starts from the same material and
   * phase states. Iterate on mean deformation velocity over the step.
   */
  class Interaction final : public Boundary
  {
    struct Sample
    {
      Index face;
      Vec weights;
    };

    // Short history as in the material iteration. Under-relax the part
    // of the iteration that is not represented by the history.
    static constexpr Index depth = 8;
    static constexpr Real relaxation = .4;
    FreeSurface::Material m_ball;
    Power* m_study;
    Optional<Shell> m_shell;
    std::vector<Sample> m_samples, m_corners;
    std::vector<Tensor> m_reference, m_inverse;
    std::vector<Real> m_radii;
    Field m_guess, m_previous, m_last, m_residuals, m_updates;
    Real m_dt, m_change, m_absolute, m_minimum, m_filmResidual;
    Index m_iterations, m_multiple, m_oldMultiple;
    bool m_recover, m_search, m_audit;
    Index m_endpointHits;
    Real m_endpointSpread;
    Real m_separation, m_oldSeparation;

    /// @param x Positions relative to the translating centre.
    void prepare(const Field& x)
    {
      m_search = false;
      for (Index i = 0; i < m_ball.faces.size(); ++i)
      {
        Tensor current;
        for (Index j = 0; j < 3; ++j)
          current.col(j) = x.col(m_ball.faces[i][j]);
        if (!(current.determinant() * m_reference[i].determinant() > 0))
        {
          if (!m_recover || current.determinant() == 0)
            Alert::Exception() << "Non-radial face " << i << Alert::Raise;
          m_search = true;
        }
        m_inverse[i] = current.inverse();
      }
    }

    /**
     * @param sample Cached facet and interpolation weights.
     * @param direction Unit ray.
     * @returns Wall radius corrected for the reference chord error.
     */
    Real locate(Sample& sample, const Vec& direction)
    {
      // For a fixed material label b the wall point is X b / |X0 b|.
      // The conical barycentric weights need not sum to one.
      constexpr Real edgeRoundoff = 1.e-11;
      Optional<Sample> exposed;
      Real low = std::numeric_limits<Real>::max(), high = 0;
      for (Index j = 0; j < m_inverse.size(); ++j)
      {
        const Index i = (sample.face + j) % m_inverse.size();
        const Vec w = m_inverse[i] * direction;
        if (w.minCoeff() >= -edgeRoundoff)
        {
          const Real r = 1 / (m_reference[i] * w).norm();
          if (!m_search)
          {
            sample = {i, r * w};
            return r;
          }
          low = std::min(low, r);
          if (r > high)
          {
            exposed = Sample{i, r * w};
            high = r;
          }
        }
      }
      if (exposed)
      {
        sample = *exposed;
        // Count distinct radii only, excluding coincident edge intersections.
        if (high - low > edgeRoundoff)
        {
          ++m_multiple;
          m_separation = std::max(m_separation, high - low);
        }
        return high;
      }
      Alert::Exception() << "Uncovered radial ray." << Alert::Raise;
      return 0;
    }

    /// Construct the end capacity and wall velocity for the current iterate.
    void predict()
    {
      m_multiple = m_oldMultiple;
      m_separation = m_oldSeparation;
      prepare(m_ball.x + m_dt * m_guess);
      for (Index i = 0; i < m_corners.size(); ++i)
        m_radii[i] = locate(m_corners[i], m_shell->rays[i]);
      m_shell->trial(m_radii, m_dt, capacity, swept);
      for (Index i = 0; i < speed.size(); ++i)
      {
        const auto& sample = m_samples[i];
        speed[i].setZero();
        for (Index j = 0; j < 3; ++j)
          speed[i] += sample.weights[j] * m_guess.col(m_ball.faces[sample.face][j]);
      }
    }

    public:
      /// @param u Speed in m/s. @param stiff Use the stiff linearization.
      Interaction(Real u, bool stiff, Power* study)
        : m_ball(u, stiff),
          m_study(study),
          m_residuals(m_ball.x.size(), depth),
          m_updates(m_ball.x.size(), depth),
          m_recover(std::getenv("S1_CONTINUE") != nullptr),
          m_audit(std::getenv("S3_RAYS") != nullptr)
      {
        for (const auto& face : m_ball.faces)
        {
          Tensor a;
          for (Index j = 0; j < 3; ++j)
            a.col(j) = m_ball.reference.col(face[j]);
          m_reference.push_back(a);
        }
        m_inverse.resize(m_reference.size());
      }

      /// @returns Full mass in kilograms for soft launches.
      Real mass() const
      {
        return 2 * m_ball.mass.sum() * rho * std::pow(FreeSurface::radius, 3);
      }

      /// @param axes Water coordinate lines.
      void attach(const std::array<Line, 3>& axes) override
      {
        m_shell.emplace(axes);
        const Index n = m_shell->plane();
        m_corners.resize(m_shell->rays.size());
        m_radii.resize(m_corners.size());
        m_samples.resize(n);
        speed.resize(n);
        impulse.resize(n);
        swept.resize(m_shell->initial().size());
        capacity.resize(swept.size());
      }

      /// @copydoc Boundary::begin
      void begin(std::vector<Node>& nodes, std::vector<Row>& rows,
        std::vector<Edge>& edges, std::vector<Port>& ports, Real dt) override
      {
        m_dt = dt;
        m_iterations = 0;
        m_filmResidual = 0;
        m_shell->metrics(nodes, rows, edges, ports);
        m_multiple = 0;
        m_separation = 0;
        prepare(m_ball.x);
        for (Index i = 0; i < m_samples.size(); ++i)
          locate(m_samples[i], m_shell->directions[i]);
        m_oldMultiple = m_multiple;
        m_oldSeparation = m_separation;
        m_guess = m_ball.v;
        predict();
      }

      /// @copydoc Boundary::update
      bool update() override
      {
        Field load = Field::Zero(3, m_ball.x.cols());
        m_absolute = 0;
        for (Index i = 0; i < impulse.size(); ++i)
        {
          m_absolute += impulse[i].norm();
          const auto& sample = m_samples[i];
          for (Index j = 0; j < 3; ++j)
            load.col(m_ball.faces[sample.face][j]) += sample.weights[j] * impulse[i];
        }
        // Centre translation is solved in Water. Project only x and z,
        // since a symmetric expansion has nonzero half-ball mean y speed.
        for (Index d : {0, 2})
        {
          load.row(d) -=
            (load.row(d).sum() / m_ball.mass.sum()) * m_ball.mass.transpose();
        }
        m_ball.trial(load, m_dt);
        const Field residual = (m_ball.y - m_ball.x) / m_dt - m_guess;
        m_change = residual.cwiseAbs().maxCoeff();
        ++m_iterations;
        if (std::getenv("S1_TRACE"))
        {
          std::cerr << "residual " << m_change << " guess " << m_guess.row(2).maxCoeff()
                    << std::endl;
        }
        constexpr Real tolerance = 1.e-6; // Fraction of launch speed.
        constexpr Index limit = 60; // Stop rather than accept a loose iteration.
        if (m_change <= tolerance)
        {
          m_minimum = 1;
          for (Index i = 0; i < capacity.size(); ++i)
            m_minimum = std::min(m_minimum, capacity[i] / m_shell->initial()[i]);
          if (m_study)
            m_study->pressureCorrection = -load.cwiseProduct(residual).sum();
          m_ball.accept(load, m_dt);
          if (m_audit)
          {
            // Probe the accepted geometry without changing the map's cached labels.
            const Index trialHits = m_multiple;
            const Real trialSpread = m_separation;
            m_multiple = 0;
            m_separation = 0;
            prepare(m_ball.x);
            if (m_search)
            {
              Sample probe{};
              for (const Vec& ray : m_shell->directions)
                locate(probe, ray);
              for (const Vec& ray : m_shell->rays)
                locate(probe, ray);
              // A reversed triangle can lie between the water rays.
              for (Index i = 0; i < m_inverse.size(); ++i)
              {
                if (m_inverse[i].determinant() * m_reference[i].determinant() >= 0)
                  continue;
                Vec centre = Vec::Zero();
                for (Index j = 0; j < 3; ++j)
                  centre += m_ball.x.col(m_ball.faces[i][j]);
                locate(probe, centre.normalized());
              }
            }
            m_endpointHits = m_multiple;
            m_endpointSpread = m_separation;
            m_multiple = trialHits;
            m_separation = trialSpread;
          }
          m_shell->commit();
          return true;
        }
        constexpr Index extended =
          4 * limit; // Restart, then two blocks of plain iteration.
        if (!residual.allFinite() || m_iterations >= (m_recover ? extended : limit))
          Alert::Exception() << "Coupling residual " << m_change << Alert::Raise;
        constexpr Real slower = relaxation / 4;
        const Index local =
          m_iterations < limit ? m_iterations : m_iterations - limit + 1;
        const Field next =
          m_guess + (m_iterations < limit ? relaxation : slower) * residual;
        m_guess = next;
        if (local > 1 && m_iterations < 2 * limit)
        {
          const Index slot = (local - 2) % depth;
          m_residuals.col(slot) = residual.reshaped() - m_previous.reshaped();
          m_updates.col(slot) = next.reshaped() - m_last.reshaped();
          const Index count = std::min(depth, local - 1);
          const Vector weights =
            m_residuals.leftCols(count).colPivHouseholderQr().solve(residual.reshaped());
          m_guess.reshaped() -= m_updates.leftCols(count) * weights;
        }
        m_last = next;
        m_previous = residual;
        predict();
        return false;
      }

      /// @copydoc Boundary::split
      bool split() const override
      {
        return m_ball.nonlinear();
      }

      /// @copydoc Boundary::film
      void film(std::vector<Node>& nodes, const std::vector<Real>& pressure, Real tension,
        Vec& v) override
      {
        const Index count = impulse.size();
        bool active = false;
        std::vector<Vec> normals(count);
        for (Index i = 0; i < count; ++i)
        {
          auto& a = nodes[i];
          a.impulse.setZero();
          active |= a.film;
          normals[i] = a.wall;
          if (a.mirror)
            normals[i].y() = 0;
          normals[i].normalize();
        }
        if (!active)
          return;
        m_ball.project();
        const Real inverse = 1 / m_ball.mass.sum();
        Field force(3, m_ball.x.cols());
        Vec mean;
        const auto trace = [&](Index i, const Field& change, const Vec& centre) {
          Vec delta = centre;
          const auto& sample = m_samples[i];
          for (Index j = 0; j < 3; ++j)
            delta += sample.weights[j] * change.col(m_ball.faces[sample.face][j]);
          return normals[i].dot(delta);
        };
        // Apply T^t to the mass-scaled film impulse. Translation is a
        // separate degree of freedom on the entire mirrored domain.
        const auto distribute = [&](const Vector& p) {
          force.setZero();
          mean.setZero();
          for (Index i = 0; i < count; ++i)
          {
            if (!nodes[i].film)
              continue;
            const Vec load = normals[i] * (std::sqrt(nodes[i].water) * p[i]);
            mean += load;
            const auto& sample = m_samples[i];
            for (Index j = 0; j < 3; ++j)
              force.col(m_ball.faces[sample.face][j]) += sample.weights[j] * load;
          }
          mean.y() = 0;
          mean *= inverse;
          for (Index d : {0, 2})
          {
            force.row(d) -= (force.row(d).sum() * inverse) * m_ball.mass.transpose();
          }
        };
        // Removing tensile failures decreases the active set on every retry.
        for (;;)
        {
          Vector r = Vector::Zero(count), sol = r;
          for (Index i = 0; i < count; ++i)
          {
            if (nodes[i].film)
            {
              r[i] = std::sqrt(nodes[i].water) *
                (trace(i, m_ball.v, v) - normals[i].dot(nodes[i].u));
            }
          }
          constexpr Real tolerance = 1.e-10;
          const Real scale = std::max(Real(1), r.norm());
          Vector p = r;
          Index iteration = 0;
          while (r.norm() > tolerance * scale)
          {
            if (++iteration > count)
              Alert::Exception() << "Film solve exceeded dimension." << Alert::Raise;
            distribute(p);
            const Field change = m_ball.response(force);
            Vector q = p;
            for (Index i = 0; i < count; ++i)
            {
              if (nodes[i].film)
                q[i] += std::sqrt(nodes[i].water) * trace(i, change, mean);
            }
            const Real old = r.squaredNorm(), alpha = old / p.dot(q);
            sol += alpha * p;
            r -= alpha * q;
            p = r + (r.squaredNorm() / old) * p;
            if (!(alpha > 0 && r.allFinite()))
              Alert::Exception() << "Invalid film search direction." << Alert::Raise;
          }
          m_filmResidual = std::max(m_filmResidual, r.norm() / scale);
          bool released = false;
          for (Index i = 0; i < count; ++i)
          {
            auto& a = nodes[i];
            const Real value = std::sqrt(a.water) * sol[i];
            if (a.film && value < -(tension + pressure[i]) * a.wall.norm())
            {
              a.film = false;
              released = true;
            }
          }
          if (released)
            continue;
          distribute(sol);
          Field prior;
          if (m_study)
            prior = m_ball.v;
          m_ball.kick(-force);
          if (m_study)
          {
            m_study->filmTransfer = force.cwiseProduct((prior + m_ball.v) / 2).sum();
            m_study->filmMotion =
              (m_ball.v - prior).colwise().squaredNorm().dot(m_ball.mass) / 2;
          }
          v -= mean;
          m_absolute = 0;
          for (Index i = 0; i < count; ++i)
          {
            nodes[i].impulse = normals[i] * (std::sqrt(nodes[i].water) * sol[i]);
            m_absolute += (impulse[i] - nodes[i].impulse).norm();
          }
          return;
        }
      }

      /// @copydoc Boundary::record
      void record(bool header, std::ostream& out) const override
      {
        m_ball.record(header, out);
        if (header)
        {
          out << ",fsi,residual,normal,minCapacity,filmResidual,multiple,separation,"
                 "repairs";
        }
        else
        {
          out << ',' << m_iterations << ',' << m_change << ',' << 2 * m_absolute << ','
              << m_minimum << ',' << m_filmResidual << ',' << m_multiple << ','
              << m_separation << ',' << m_shell->repairs();
        }
        if (m_audit)
        {
          if (header)
            out << ",endpointHits,endpointSpread";
          else
            out << ',' << m_endpointHits << ',' << m_endpointSpread;
        }
        if (m_study)
        {
          if (header)
            out << ",acceptedCorrection";
          else
            out << ',' << 2 * m_study->pressureCorrection;
        }
      }
  };
}

int main()
{
  using namespace Entry;
  std::string path, mode;
  Real r, u, angle, mass;
  if (!(std::cin >> path >> mode >> r >> u >> angle >> mass))
    return EXIT_FAILURE;
  if (mode == "tangentCheck")
  {
    FreeSurface::Material(u, true).verify();
    return EXIT_SUCCESS;
  }
  std::ofstream out(path + ".csv"), status(path + ".status");
  const auto start = std::chrono::steady_clock::now();
  try
  {
    const bool soft = mode == "soft" || mode == "balance";
    Optional<Power> study;
    if (const char* law = std::getenv("S2_LAW"))
    {
      if (!soft)
        throw std::invalid_argument("S2 requires the nonlinear solid.");
      study.emplace(mode, law, "both", "dual", u);
    }
    Interaction body(u, !soft, study ? &*study : nullptr);
    std::string controls;
    std::getline(std::cin, controls);
    std::ostringstream data;
    data << std::setprecision(17) << mode << ' ' << r << ' ' << u << ' ' << angle << ' '
         << (soft ? body.mass() : mass) << controls;
    std::istringstream input(data.str());
    Water().run(
      input, out, &body, mode == "soft" ? .002 / r : 0, study ? &*study : nullptr);
    status << "done";
  }
  catch (const std::exception& e)
  {
    status << "failed " << e.what() << std::endl;
    return EXIT_FAILURE;
  }
  status
    << " seconds="
    << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
    << std::endl;
}
