FROM ubuntu:24.04

# Multi-architecture base: no forced x86 emulation on Apple Silicon.
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    build-essential clang clangd clang-format clang-tidy lldb gdb \
    cmake ninja-build git cppcheck pkg-config sudo ca-certificates \
    libcmocka-dev libgsl-dev libfftw3-dev libopenblas-dev libcfitsio-dev \
    python3 python3-numpy python3-matplotlib python3-pil doxygen \
    && rm -rf /var/lib/apt/lists/*

# Ubuntu 24.04 base images may already provide a UID 1000 user.
RUN if id ubuntu >/dev/null 2>&1; then \
      usermod -l developer -d /home/developer -m -s /bin/bash ubuntu && \
      groupmod -n developer ubuntu; \
    else useradd -m -s /bin/bash developer; fi \
    && echo 'developer ALL=(ALL) NOPASSWD:ALL' > /etc/sudoers.d/developer \
    && chmod 0440 /etc/sudoers.d/developer

ENV MPLBACKEND=Agg
USER developer
