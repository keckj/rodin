add_library(FreeSurfaceFlow STATIC Flow.cpp Tetrahedron.cpp WaterAudit.cpp)
target_link_libraries(FreeSurfaceFlow PUBLIC
  Rodin::Math Rodin::Solver Rodin::Geometry Rodin::Variational Rodin::MMG Rodin::PETSc)
add_executable(PETSc_FreeSurface FreeSurface.cpp)
target_link_libraries(PETSc_FreeSurface PRIVATE FreeSurfaceFlow)
add_executable(PETSc_Disk Disk.cpp Pool.cpp)
target_link_libraries(PETSc_Disk PRIVATE FreeSurfaceFlow)
add_executable(PETSc_Ball Ball.cpp)
target_link_libraries(PETSc_Ball PRIVATE FreeSurfaceFlow)
add_executable(PETSc_Immersed Immersed.cpp)
target_link_libraries(PETSc_Immersed PRIVATE FreeSurfaceFlow)
add_executable(PETSc_Entry Entry.cpp Basin.cpp Impact.cpp Frame.cpp Motion.cpp Remesh.cpp WetPatch.cpp Traction.cpp)
target_link_libraries(PETSc_Entry PRIVATE FreeSurfaceFlow)
add_executable(PETSc_Withdrawal EXCLUDE_FROM_ALL
  Withdrawal.cpp Basin.cpp Impact.cpp Motion.cpp Remesh.cpp WetPatch.cpp)
target_link_libraries(PETSc_Withdrawal PRIVATE FreeSurfaceFlow)
add_executable(PETSc_Replay EXCLUDE_FROM_ALL
  Replay.cpp Basin.cpp Impact.cpp Frame.cpp Motion.cpp Remesh.cpp WetPatch.cpp)
target_link_libraries(PETSc_Replay PRIVATE FreeSurfaceFlow)
add_executable(PETSc_CoverCheck EXCLUDE_FROM_ALL
  CoverCheck.cpp Basin.cpp Motion.cpp Remesh.cpp WetPatch.cpp Traction.cpp)
target_link_libraries(PETSc_CoverCheck PRIVATE FreeSurfaceFlow)
