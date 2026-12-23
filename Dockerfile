# mimosa: reference selection for viral (meta)genome assembly
# Build from the repository root:
#   docker build -t mimosa:1.0.0 .

FROM python:3.13-slim-trixie

LABEL org.opencontainers.image.title="mimosa" \
      org.opencontainers.image.version="1.0.0" \
      org.opencontainers.image.source="https://github.com/DOH-JDJ0303/mimosa"

# PYTHONNOUSERSITE: ignore ~/.local packages, which Singularity/Apptainer can
#   expose by mounting the user's home directory.
# OPENBLAS_NUM_THREADS: stop numpy/scipy starting a thread per host core.
ENV PYTHONNOUSERSITE=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    OPENBLAS_NUM_THREADS=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1

# minimap2: aligner that mimosa calls.
# procps:   provides ps, which Nextflow needs to collect task metrics.
RUN apt-get update \
    && apt-get install -y --no-install-recommends minimap2 procps \
    && rm -rf /var/lib/apt/lists/*

# Pinned and installed first, so code changes don't reinstall them.
RUN pip install "numpy==2.5.5" "scipy==1.18.1" "screed==1.2.0"

# README.md* is a glob so the build works whether or not the file exists.
COPY pyproject.toml LICENSE README.md* /opt/mimosa/
COPY src /opt/mimosa/src
RUN pip install --no-deps /opt/mimosa && rm -rf /opt/mimosa

# Fail the build if anything mimosa needs is missing.
RUN mimosa --version && minimap2 --version && ps --version && bash --version

# No ENTRYPOINT: Nextflow runs its own bash command in the container.
# No USER: Nextflow or the container engine sets it.
CMD ["mimosa", "--help"]
