FROM docker.io/library/python:3.13-slim-trixie AS dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    autoconf automake build-essential ca-certificates cmake file git libtool \
    m4 nasm ninja-build patch perl pkg-config texinfo unzip zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY cmake/ cmake/
COPY deps/ deps/
ARG JOBS=4
ENV CMAKE_BUILD_PARALLEL_LEVEL=${JOBS}
RUN cmake -G Ninja -S deps -B deps/build -DCMAKE_BUILD_TYPE=Release -DSLIC3R_CAD=OFF \
    && cmake --build deps/build --parallel 1

FROM dependencies AS build
COPY CMakeLists.txt version.inc LICENSE.txt ./
COPY deps_src/ deps_src/
COPY src/ src/
RUN cmake -G Ninja -S . -B build -DCMAKE_BUILD_TYPE=Release -DSLIC3R_CAD=OFF \
    && cmake --build build --target orca-engine && strip build/src/orca-engine

FROM docker.io/library/python:3.13-slim-trixie AS runtime
RUN apt-get update && apt-get install -y --no-install-recommends libstdc++6 zlib1g libgomp1 \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY api/requirements.txt api/
RUN pip install --no-cache-dir -r api/requirements.txt
COPY --from=build /src/build/src/orca-engine /usr/local/bin/orca-engine
COPY resources/ resources/
COPY LICENSE.txt ./
COPY api/ api/
ENV ORCA_ENGINE=/usr/local/bin/orca-engine ORCA_PROFILES=/app/resources/profiles \
    PYTHONDONTWRITEBYTECODE=1 HOME=/tmp
USER 65532:65532
EXPOSE 8000
CMD ["uvicorn", "api.main:app", "--host", "0.0.0.0", "--port", "8000", "--workers", "1"]
