FROM ubuntu:24.04

RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    openjdk-21-jdk-headless libharfbuzz0b fontconfig fonts-dejavu-core \
    maven git ca-certificates \
    && rm -rf /var/lib/apt/lists/*

USER ubuntu
