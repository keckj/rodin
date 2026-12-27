/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Replay.cpp
 * @brief Drive the water with recorded piecewise linear material trajectories.
 *
 * Arguments are the motion directory, pitch in radii and time step in us.
 * An optional positive output period in us saves the fluid and solid mesh.
 * Append --rim pitch for a local water pitch in radii, or --deep-rim pitch
 * to refine the initial water column as well.
 * Append --test name last for a single diagnostic variation (see Rim.md).
 * See doc/experiments/ObliqueEntry.md for file formats and units.
 */
#include "Impact.h"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace FreeSurface
{
  namespace
  {
    template <class Cell>
    void connectivity(const std::string& path, std::vector<Cell>& result)
    {
      std::ifstream input(path);
      while (input >> std::ws && !input.eof())
      {
        Cell t;
        for (Index& i : t)
        {
          if (!(input >> i))
            throw std::runtime_error("Incomplete connectivity in " + path);
        }
        result.push_back(t);
      }
      if (result.empty())
        throw std::runtime_error("Missing or empty " + path);
    }

    // The half-body mesh is supplied once. Use its reference volumes for
    // the centroid throughout, including when the body changes shape.
    Vector weights(const Field& X, const Body& body)
    {
      Vector mass = Vector::Zero(X.cols());
      for (const auto& t : body.cells)
      {
        Tensor A;
        for (Index j = 0; j < 3; ++j)
          A.col(j) = X.col(t[j + 1]) - X.col(t[0]);
        const Real share = std::abs(A.determinant()) / 24;
        for (Index i : t)
          mass[i] += share;
      }
      if (!(mass.minCoeff() > 0))
        throw std::runtime_error("Invalid reference masses.");
      return mass / mass.sum();
    }

    constexpr Index frameUs = 100;
    std::vector<Field> readFrames(const std::string& path, Index nodes)
    {
      std::ifstream file(path);
      std::string line;
      std::getline(file, line);
      if (line != "us,node,x,y,z")
        throw std::runtime_error("Expected us,node,x,y,z in " + path);
      std::vector<Field> frames;
      Index count = 0;
      while (std::getline(file, line))
      {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        Index us, i;
        Vec x;
        if (!(row >> us >> i >> x.x() >> x.y() >> x.z()) ||
          us != frameUs * (count / nodes) || i != count % nodes || !x.allFinite())
          throw std::runtime_error("Invalid frame or material numbering.");
        if (!i)
          frames.emplace_back(3, nodes);
        frames.back().col(i) = x / radius;
        ++count;
      }
      if (frames.size() < 2 || count % nodes)
        throw std::runtime_error("Incomplete motion.");
      return frames;
    }

    // Surface-only recordings have no interior quadrature. Use the supplied
    // mass centres for diagnostics. Never use any recorded reaction as a load.
    Points centres(
      const std::string& dir, const Body& body, const std::vector<Field>& frames)
    {
      Points result;
      if (!body.cells.empty())
      {
        const Vector m = weights(frames.front(), body);
        for (const Field& x : frames)
          result.emplace_back(x * m);
      }
      else
      {
        std::ifstream file(dir + "/q6-source.csv");
        std::string line;
        std::getline(file, line);
        while (std::getline(file, line))
        {
          std::replace(line.begin(), line.end(), ',', ' ');
          std::istringstream row(line);
          Index us;
          Real time, x, z;
          if (!(row >> us >> time >> x >> z) || us != frameUs * result.size())
            throw std::runtime_error("Invalid centre clock.");
          result.emplace_back(x / radius, 0, z / radius);
        }
        if (result.size() != frames.size())
          throw std::runtime_error("Missing surface centres.");
      }
      for (auto& x : result)
        x.y() = 0;
      return result;
    }

    void replay(const std::string& dir, Real pitch, Index ticks, Index period,
      Optional<Real> rimPitch, bool deep, StringView test)
    {
      using Clock = std::chrono::steady_clock;
      const auto begin = Clock::now();
      Body body;
      if (std::ifstream(dir + "/q6-tetrahedra.txt"))
        connectivity(dir + "/q6-tetrahedra.txt", body.cells);
      connectivity(dir + "/q6-triangles.txt", body.skin);
      Index nodes = 0;
      for (const auto& t : body.cells)
      {
        for (Index i : t)
          nodes = std::max(nodes, i + 1);
      }
      for (const auto& t : body.skin)
      {
        for (Index i : t)
        {
          if (body.cells.empty())
            nodes = std::max(nodes, i + 1);
          else if (i >= nodes)
            throw std::runtime_error("Invalid skin index.");
        }
      }
      const auto frames = readFrames(dir + "/q6-motion.csv", nodes);
      const auto path = centres(dir, body, frames);
      const Index parts = frameUs * 1000 / ticks;
      const Real dt = ticks * 1.e-9 * wave / radius;
      constexpr Real volume = radius * radius * radius;
      const Real momentum = shear * volume / wave;
      Basin pool(pitch, {-8, 0, -10}, {24, 10, 18}, 0, false);
      pool.height = false;
      pool.solid = &body;
      if (test == "sharp")
        pool.rounding = 0;
      else if (test == "inviscid")
        pool.trial = Basin::Trial::Inviscid;
      else if (test == "nocap")
        pool.trial = Basin::Trial::NoCapillarity;
      else if (test == "angles")
        pool.trial = Basin::Trial::AllOrientations;
      else if (test == "material")
        pool.trial = Basin::Trial::Material;
      else if (test == "noslide")
        pool.trial = Basin::Trial::NoSlide;
      else if (test == "tangent")
        pool.trial = Basin::Trial::Tangent;
      else if (test == "tight" && rimPitch)
        pool.gapPitch = *rimPitch;
      else if (test == "midpoint" || test == "minmod" || test == "recovered")
      {
        pool.flux = 1;
        pool.minmod = test == "minmod";
        pool.recovered = test == "recovered";
      }
      else if (!test.empty())
        Alert::Exception() << "Invalid replay diagnostic." << Alert::Raise;
      Field X = frames.front();
      Vec impulse = Vec::Zero(), residual = Vec::Zero(), speed = Vec::Zero();
      Real mismatch = 0;
      std::ofstream out("history.csv");
      out << "step,time,x,z,vx,vz,bottom,wet,depth,volume,det,umax,fluid,ix,iz,"
             "px,pz,mismatch,penetration,wall"
          << std::endl
          << std::setprecision(16);
      for (Index k = 0;; ++k)
      {
        const Index frame = k / parts;
        Vec centre = path[frame];
        if (k % parts)
          centre += (path[frame + 1] - path[frame]) * (Real(k % parts) / parts);
        if (rimPitch)
          pool.resolve(X, centre, *rimPitch, deep);
        if (period && (k * ticks) % period == 0)
          pool.save(k * ticks / 1000, body, X);
        out << k << ',' << k * ticks * 1.e-9 << ',' << centre.x() * radius << ','
            << centre.z() * radius << ',' << speed.x() * wave << ',' << speed.z() * wave
            << ',' << X.row(2).minCoeff() * radius << ','
            << pool.contactArea * radius * radius << ',' << pool.depth * radius << ','
            << pool.mass.sum() * volume / rho << ',' << pool.minimum * volume << ','
            << wave * pool.velocity.colwise().norm().maxCoeff() << ','
            << shear * volume * pool.kinetic(pool.velocity) << ','
            << momentum * impulse.x() << ',' << momentum * impulse.z() << ','
            << momentum * residual.x() << ',' << momentum * residual.z() << ','
            << momentum * mismatch << ',' << radius * pool.penetration << ','
            << std::chrono::duration<Real>(Clock::now() - begin).count() << std::endl;
        if (frame + 1 == frames.size())
          break;
        const Real alpha = Real(k % parts + 1) / parts;
        Field Y = (1 - alpha) * frames[frame] + alpha * frames[frame + 1];
        Field V = (Y - X) / dt;
        speed = (path[frame + 1] - path[frame]) / (parts * dt);
        const Vec before = pool.velocity * pool.mass;
        Impact water(pool, dt);
        water.start = X;
        water.arms = (X + Y) / 2;
        for (auto& d : water.diagonal)
          d = Vector::Zero(nodes);
        Vec load = Vec::Zero();
        water.material = [&](const Field& force) -> Field {
          load = force.rowwise().sum();
          return Y;
        };
        const Vec reaction = water.solve(centre, V, 0, false);
        impulse += reaction;
        mismatch = (reaction - load).norm();
        residual += pool.velocity * pool.mass - before + reaction - water.support;
        residual.z() += pool.g * dt * pool.mass.sum();
        if (mismatch > 1.e-8 || std::hypot(residual.x(), residual.z()) > 1.e-8)
          throw std::runtime_error("Unbalanced prescribed impulse.");
        X = std::move(Y);
      }
    }
  }
}

int main(int argc, char** argv)
{
  using namespace FreeSurface;
  try
  {
    StringView test;
    if (argc >= 6 && StringView(argv[argc - 2]) == "--test")
    {
      test = argv[argc - 1];
      argc -= 2;
    }
    Optional<Real> rimPitch;
    const bool deep = argc >= 6 && StringView(argv[argc - 2]) == "--deep-rim";
    if (deep || (argc >= 6 && StringView(argv[argc - 2]) == "--rim"))
    {
      rimPitch = std::stod(argv[argc - 1]);
      argc -= 2;
    }
    if (argc != 4 && argc != 5)
      throw std::runtime_error("Expected motion_directory pitch dt_us [period_us].");
    const Real pitch = std::stod(argv[2]);
    const auto ticks = std::llround(1000 * std::stod(argv[3]));
    if (!(pitch > 0 && ticks > 0 && (1000 * frameUs) % ticks == 0))
      throw std::runtime_error("Require positive pitch and a subdivision of 100 us.");
    const auto period = argc == 5 ? std::llround(1000 * std::stod(argv[4])) : 0;
    if (argc == 5 && (period <= 0 || period % ticks || period % 1000))
      throw std::runtime_error("Require whole microseconds and whole steps per output.");
    replay(argv[1], pitch, ticks, period, rimPitch, deep, test);
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
