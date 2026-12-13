# Orca Engine

Build Release with CMake and keep the C++17 engine independent of desktop libraries. Use the local dependency prefix or build deps first. Preserve upstream profile formats and 3MF compatibility. Changes to the engine must be checked against real slices. Keep command line file handling separate from the HTTP interface, which must use generated job paths and prevent post-processing scripts from running.

Use the native Catch2 suites for library changes and Python tests for the API and executable. Test instructions are in README.md and tests/AGENTS.md. Keep upstream license notices and source attribution.
