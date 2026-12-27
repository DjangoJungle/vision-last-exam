# VLE solver environment for bio-diatom-nitzschia-001
FROM python:3.11-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
    libgl1 \
    libglib2.0-0 \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir \
    numpy \
    scipy \
    pillow \
    opencv-python-headless

WORKDIR /workspace
COPY assets/references /workspace/references
COPY assets/specimens /workspace/specimens

CMD ["sleep", "infinity"]
