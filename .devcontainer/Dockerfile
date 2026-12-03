FROM --platform=linux/amd64 python:3.12.1-bookworm AS base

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
    libgomp1 \
    tmux \
    vim \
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

# Final stage
FROM base
COPY --from=fftw-builder /usr/local/lib/libfftw* /usr/local/lib/
COPY --from=fftw-builder /usr/local/include/fftw3* /usr/local/include/

# Link and cache FFTW library
RUN ldconfig

# Install uv (Python package and environment manager)
COPY --from=ghcr.io/astral-sh/uv:0.13.12 /uv /uvx /bin/

ENV FSLDIR=/usr/local/fsl
ENV FSLOUTPUTTYPE=NIFTI_GZ
ENV FREESURFER_HOME=/freesurfer
ENV PATH="${PATH}:/usr/local/fsl/bin:/usr/local/mrtrix3_build/bin:/usr/local/ants/bin:/usr/local/tortoise/bin:/freesurfer"
ENV LD_LIBRARY_PATH="${LD_LIBRARY_PATH}:/usr/local/ants/lib:/usr/local/lib"
ENV PYTHONPATH="/usr/local/mrtrix3_build/lib"

# Create development user
RUN useradd -m -s /bin/bash vscode
# Install Claude Code as vscode
USER vscode
RUN curl -fsSL https://claude.ai/install.sh | bash
ENV PATH="/home/vscode/.local/bin:${PATH}"
# Restore root for Dev Container Features
USER root
