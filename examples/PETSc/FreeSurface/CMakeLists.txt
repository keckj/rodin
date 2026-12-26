add_library(FreeSurfaceFlow STATIC Flow.cpp)
target_link_libraries(FreeSurfaceFlow PUBLIC
  Rodin::Math Rodin::Solver Rodin::Geometry Rodin::Variational Rodin::MMG Rodin::PETSc)
add_executable(PETSc_FreeSurface FreeSurface.cpp Tetrahedron.cpp)
target_link_libraries(PETSc_FreeSurface PRIVATE FreeSurfaceFlow)
add_executable(PETSc_Disk Disk.cpp)
target_link_libraries(PETSc_Disk PRIVATE FreeSurfaceFlow)
