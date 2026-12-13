# Orca Engine

Headless filament slicing derived from [OrcaSlicer](https://github.com/OrcaSlicer/OrcaSlicer) at [44305b1178](https://github.com/OrcaSlicer/OrcaSlicer/commit/44305b1178e994178a0de95a355b68b4d7ce9728). This independent project retains the C++ slicing library, print profiles, file readers and geometry tests. It has no desktop interface.

The native `orca-engine` executable validates or slices one plate per invocation. A separate HTTP service runs it in a private directory per request, limits concurrent jobs and streams the resulting G-code. Either interface can run without a display. No desktop application, printer connection or cloud account is needed.

## Run the service

Build from the repository root. A clean image build compiles the pinned C++ dependencies, including Open CASCADE, CGAL and OpenCV. Allow time and memory for that first build. Reduce `JOBS` on smaller hosts.

```sh
docker build --build-arg JOBS=4 -t orca-engine .
docker run --rm -p 127.0.0.1:8000:8000 --memory=8g --cpus=4 \
  -e ORCA_CONCURRENCY=1 orca-engine
```

Podman uses the same Dockerfile. The image runs as an unprivileged user. The API has no authentication or TLS. Keep it on a trusted network with access controls, isolate untrusted uploads and review generated G-code before sending it to a printer. A worker subprocess provides failure isolation, but shares the service's filesystem permissions.

## Slice a model

With the service running, try the bundled 20 mm cube. This example uses curl and jq.

```sh
base=http://127.0.0.1:8000
curl -fsS "$base/health"
curl -fsS "$base/v1/printers?search=MK3S"
curl -fsS -F file=@tests/data/20mm_cube.obj "$base/v1/validate"

id=$(curl -fsS "$base/v1/slices" \
  -F file=@tests/data/20mm_cube.obj \
  -F 'printer=Prusa MK3S 0.4 nozzle' \
  -F 'filament=Generic PLA @Prusa' \
  -F 'process=0.20mm Quality @MK3S' \
  -F 'settings={"layer_height":0.25,"wall_loops":3}' | jq -er .id)

while state=$(curl -fsS "$base/v1/slices/$id"); do
  echo "$state" | jq .
  case $(echo "$state" | jq -r .status) in
    completed) curl -fsS "$base/v1/slices/$id/gcode" -o cube.gcode; break ;;
    failed) break ;;
    *) sleep 1 ;;
  esac
done
curl -fsS -X DELETE "$base/v1/slices/$id"
```

## HTTP contract

| Method and path | Result |
| --- | --- |
| `GET /health` | Checks the executable and profile directory. Returns 503 when they are missing. |
| `GET /source` | Source location for the deployed version. |
| `GET /openapi.json` | Machine-readable endpoint definitions. |
| `GET /v1/printers`, `/v1/filaments`, `/v1/processes` | Installed preset names. Filter with `search` and page with `offset` and `limit` (default 100, maximum 1000). The catalog lists all vendors. Validate the chosen combination before slicing. |
| `POST /v1/validate` | Synchronously loads the model and configuration and checks printability. Full slicing can uncover additional errors. |
| `POST /v1/slices` | Returns 202 with a job ID and a `Location` header. |
| `GET /v1/slices/{id}` | Returns `queued`, `running`, `completed` or `failed` with progress, statistics or an error. |
| `GET /v1/slices/{id}/gcode` | Downloads the completed job. Returns 409 until a result is available. |
| `DELETE /v1/slices/{id}` | Cancels a pending job or removes its result. Returns 204. Unknown or expired IDs return 404. |

Both POST endpoints accept multipart form data. Supply an STL, OBJ or 3MF in `file`. Optional fields are `printer`, `filament`, `process`, a one-based `plate` (default 1) and `settings` (a JSON object of Orca option names and scalar or array values). Use exact preset names. Single meshes use OrcaSlicer’s placement algorithm. Multiple raw objects are centered together. For 3MF projects, the selected plate retains its layout. The worker combines the system presets with embedded settings, replaces explicitly selected preset categories, applies plate settings, then applies the submitted overrides.

The default raw-mesh setup uses MyKlipper 0.4 nozzle, Generic PLA @System and 0.20mm Standard @MyKlipper. Choose the actual machine and material before using the result. The API targets FFF printing. It returns plain G-code. It does not generate thumbnails, export sliced 3MF archives, execute post-processing scripts, or send jobs to printers. An OBJ upload contains a single file and cannot supply a bundle of external material files.

### Service settings

Use one ASGI process. Jobs and results belong to that process and are discarded on restart. Completed jobs can be evicted before expiry when the queue fills. Restart the service after replacing the bundled profiles.

| Environment variable | Default | Purpose |
| --- | --- | --- |
| `ORCA_ENGINE` | `build/src/orca-engine` | Executable path. The container sets this to `/usr/local/bin/orca-engine`. |
| `ORCA_PROFILES` | `resources/profiles` | Read-only vendor profile tree. |
| `ORCA_CONCURRENCY` | 2 | Concurrent native workers, including validations. Each uses TBB internally. |
| `ORCA_MAX_JOBS` | 32 | Job capacity. Busy requests return 429. |
| `ORCA_MAX_UPLOAD_MB` | 64 | Maximum model size in MiB. Expanded 3MFs are limited to 16 times this size and 16,384 entries. |
| `ORCA_TIMEOUT_SECONDS` | 300 | Maximum running time per worker. |
| `ORCA_RETENTION_SECONDS` | 3600 | Maximum idle result age before cleanup. |
| `ORCA_SOURCE_URL` | This repository | Set to the corresponding source for your exact deployment. |

## Native Release build

The Linux build needs a C++17 toolchain, CMake, Ninja, Git, Perl, pkg-config, Autotools, libtool, NASM, Texinfo, zlib headers and standard archive utilities. See the Dockerfile for a Debian example. The dependency build creates a private prefix. Keep it separate from the main build. If you use mise, make sure its NASM and ccache shims resolve to installed versions before configuration. For example, run the commands in a shell launched with `mise exec cmake@3.31.12 ninja@1.13.2 conda:nasm@2.16.03 github:ccache/ccache@4.14.3 -- bash`.

```sh
export CMAKE_BUILD_PARALLEL_LEVEL=4
cmake -G Ninja -S deps -B deps/build -DCMAKE_BUILD_TYPE=Release -DSLIC3R_CAD=OFF
cmake --build deps/build --parallel 1
cmake -G Ninja -S . -B build -DCMAKE_BUILD_TYPE=Release -DSLIC3R_CAD=OFF -DBUILD_TESTS=ON
cmake --build build --config Release --target orca-engine

build/src/orca-engine validate --profiles resources/profiles --input tests/data/20mm_cube.obj
build/src/orca-engine slice --profiles resources/profiles --input tests/data/20mm_cube.obj --output cube.gcode
```

Point CMake at an existing compatible native dependency install with `-DCMAKE_PREFIX_PATH=/absolute/path/to/usr/local` to reuse it. The worker accepts `--printer`, `--filament`, `--process`, `--plate` and `--settings path/to/overrides.json`. Its final stdout line is JSON. A failed call returns a nonzero exit status. Progress events go to stderr.

For local HTTP development, use Python 3.11 or newer from the repository root.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r api/requirements.txt
.venv/bin/uvicorn api.main:app --host 127.0.0.1 --port 8000 --workers 1
```

## Verify

```sh
.venv/bin/python -m pip install -r tests/api/requirements.txt
.venv/bin/python -m pytest -q tests/api tests/engine
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

Set `ORCA_TEST_URL=http://127.0.0.1:8000` to run `tests/engine/test_live.py` against a running container. Otherwise the tests exercise the API and local executable together. Compare output with a matching OrcaSlicer build using `python3 tests/engine/parity.py --slicer /path/to/orca-slicer`. Add `--api-url http://127.0.0.1:8000` to compare the HTTP download with the same reference. Use the exact upstream commit linked above, since different revisions can report the same development version. The comparison checks layer boundaries, executable commands except M73 progress, preset IDs, selected settings, filament use and estimated time on a tablet stand with two different configurations.

## Provenance

Orca Engine builds on the work of the OrcaSlicer, Bambu Studio, PrusaSlicer and Slic3r contributors. See the [upstream history](https://github.com/OrcaSlicer/OrcaSlicer#some-background). The pressure advance calibration pattern includes work adapted from Andrew Ellis and Sineos. Original copyright notices and third-party licenses apply.

The project is licensed under the [GNU Affero General Public License v3](LICENSE.txt). Operators of modified versions must prominently offer remote users free access to the corresponding source for the version they run.
