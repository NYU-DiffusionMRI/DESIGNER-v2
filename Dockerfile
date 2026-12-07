# Use an official Python runtime as a parent image
FROM python:3.12.4-bookworm AS base

# Copy dependencies from other images
COPY --from=nyudiffusionmri/fsl:2025-06-16 /usr/local/fsl /usr/local/fsl
COPY --from=nyudiffusionmri/mrtrix3:2026-01-13 /usr/local/mrtrix3/build /usr/local/mrtrix3_build
COPY --from=nyudiffusionmri/ants:2025-06-20 /usr/local/ants /usr/local/ants
COPY --from=nyudiffusionmri/tortoise:2026-10-21 /usr/local/tortoise /usr/local/tortoise

# python runtime dependencies needed for synthstrip are managed by DESIGNER
COPY --from=nyudiffusionmri/synthstrip:2026-11-17 /freesurfer/mri_synthstrip /freesurfer/mri_synthstrip
COPY --from=nyudiffusionmri/synthstrip:2026-11-17 /freesurfer/models /freesurfer/models

# Install common dependencies
RUN apt-get -qq update \
    && apt-get install -yq --no-install-recommends \
    libgl1-mesa-dev \
    cmake \
    make \
    gcc \
    g++ \
    wget \
    hdf5-tools \
    libhdf5-serial-dev \
    liblapack-dev \
    libopenblas-dev \
    libgomp1 \
    pkg-config \
    && rm -rf /var/lib/apt/lists/*

# FFTW build stage
FROM base AS fftw-builder

WORKDIR /tmp
# Download FFTW (this layer will be cached unless the URL changes)
RUN wget http://www.fftw.org/fftw-3.3.10.tar.gz \
    && tar xzf fftw-3.3.10.tar.gz \
    && cd fftw-3.3.10 \
    && ./configure \
        --enable-shared \
        --disable-static \
        --enable-threads \
        --disable-doc \
        --enable-sse2 \
        --enable-avx \
        CFLAGS="-O3 -fPIC" \
    && make -j$(nproc) \
    && make install \
    && cd / \
    && rm -rf /tmp

# Production stage
FROM base AS production
COPY --from=fftw-builder /usr/local/lib/libfftw* /usr/local/lib/
COPY --from=fftw-builder /usr/local/include/fftw3* /usr/local/include/

# Link and cache FFTW library
RUN ldconfig

# Install uv (Python package and environment manager)
COPY --from=ghcr.io/astral-sh/uv:0.13.12 /uv /uvx /bin/
# Use the image's Python, compile bytecode for faster startup, copy (not hardlink) from the cache mount
ENV UV_PYTHON_DOWNLOADS=never \
    UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy

WORKDIR /app

# Two-step installation for Docker layer caching
# Step 1: Install dependencies only (cached unless pyproject.toml/uv.lock change)
COPY pyproject.toml uv.lock .python-version ./
RUN --mount=type=cache,target=/root/.cache/uv \
    uv sync --locked --no-dev --no-install-project

COPY . .

# Step 2: Install designer2 itself (builds the C++ extension) as a regular, non-editable package
RUN --mount=type=cache,target=/root/.cache/uv \
    uv sync --locked --no-dev --no-editable

ENV FSLDIR=/usr/local/fsl
ENV FSLOUTPUTTYPE=NIFTI_GZ
ENV FREESURFER_HOME=/freesurfer
# .venv/bin goes first so our "designer" takes precedence over FSL's "designer"
ENV PATH="/app/.venv/bin:${PATH}:/usr/local/fsl/bin:/usr/local/mrtrix3_build/bin:/usr/local/ants/bin:/usr/local/tortoise/bin:/freesurfer"
ENV LD_LIBRARY_PATH="/usr/local/mrtrix3_build/src:/usr/local/mrtrix3_build/core:/usr/local/ants/lib:/usr/local/lib"
ENV PYTHONPATH="/usr/local/mrtrix3_build/lib"
RUN echo ". /usr/local/fsl/etc/fslconf/fsl.sh" >> /root/.bashrc

# Test stage
FROM production AS test

# Copy only the tests directory from the test-context
COPY --from=test-context . /app/tests

# Add the dev dependency group (pytest etc.) and reinstall designer2 in editable mode.
# Editable mode builds designer2.rpg in-place under /app/designer2, so it is importable even when
# /app shadows the site-packages install (e.g. pytest run from /app).
RUN --mount=type=cache,target=/root/.cache/uv \
    uv sync --locked
