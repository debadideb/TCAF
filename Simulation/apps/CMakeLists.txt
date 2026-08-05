# Drivers. Each app is a thin main() -- all real work belongs in tcaf_core so
# that tests can exercise it too.
#
# Once tcaf_core exists, each target links it alongside tcaf_options:
#   target_link_libraries(sod_shock PRIVATE tcaf_core tcaf_options)

add_executable(sod_shock sod_shock.cpp)
target_link_libraries(sod_shock PRIVATE tcaf_options)
