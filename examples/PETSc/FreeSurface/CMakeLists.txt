add_executable(PETSc_FreeSurface FreeSurface.cpp Flow.cpp)
target_link_libraries(PETSc_FreeSurface PRIVATE
  Rodin::Math Rodin::Solver Rodin::Geometry Rodin::Variational Rodin::MMG Rodin::PETSc)
