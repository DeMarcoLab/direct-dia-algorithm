# fastdia container (docs/install.md): the fastdia binary plus AlphaPeptDeep's pre-trained model,
# for servers and Slurm clusters (Docker, or Apptainer/Singularity: apptainer pull docker://...).
#
#   docker build -t fastdia .
#   docker run --rm -v "$PWD":/data -w /data fastdia search --fasta human.fasta --run run1.raw --out report.tsv
#
# The build needs network access for the model stage (AlphaPeptDeep's release zip from GitHub) and the .raw reader
# stage (Thermo's packages from GitHub, nuget.org).
# The image contains Thermo's RawFileReader: see /opt/fastdia/share/doc/fastdia/THIRD-PARTY-TERMS.txt.

# 1. Convert AlphaPeptDeep's released weights (Apache-2.0) into fastdia's .fdmodel (tools/apd_weights.py).
FROM python:3.12-slim AS model
RUN pip install --no-cache-dir "numpy>=2,<3"
COPY tools/apd_weights.py tools/_deps.py /src/
RUN python -I /src/apd_weights.py --out /model/alphapeptdeep-v3.fdmodel

# 2. fastdia-raw, the helper that reads Thermo .raw files (rawreader/), with its own .NET runtime inside.
FROM mcr.microsoft.com/dotnet/sdk:8.0 AS rawreader
COPY rawreader /src/rawreader
COPY packaging/build-rawreader.sh packaging/THIRD-PARTY-TERMS.txt /src/packaging/
RUN bash /src/packaging/build-rawreader.sh /rawreader linux-x64

# 3. Build fastdia (portable: no -march=native; the AVX2/AVX-512 kernels are picked at run time).
FROM ubuntu:24.04 AS build
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends g++ cmake make \
    && rm -rf /var/lib/apt/lists/*
COPY CMakeLists.txt LICENSE NOTICE README.md /src/
COPY app /src/app
COPY include /src/include
COPY src /src/src
COPY tests /src/tests
COPY third_party /src/third_party
COPY packaging/THIRD-PARTY-TERMS.txt /src/packaging/
COPY --from=model /model/alphapeptdeep-v3.fdmodel /model/alphapeptdeep-v3.fdmodel
RUN cmake -S /src -B /build -DCMAKE_BUILD_TYPE=Release -DFASTDIA_MODEL_FILE=/model/alphapeptdeep-v3.fdmodel \
    && cmake --build /build --parallel \
    && ctest --test-dir /build --output-on-failure \
    && cmake --install /build --prefix /opt/fastdia --strip

# 4. Small runtime image: the binary, the model and the OpenMP runtime.
FROM ubuntu:24.04
RUN apt-get update && apt-get install -y --no-install-recommends libgomp1 libstdc++6 \
    && rm -rf /var/lib/apt/lists/*
COPY --from=build /opt/fastdia /opt/fastdia
COPY --from=rawreader /rawreader /opt/fastdia/share/fastdia/rawreader
ENV PATH=/opt/fastdia/bin:$PATH
LABEL org.opencontainers.image.title="fastdia" \
      org.opencontainers.image.description="Library-free (direct-DIA) proteomics search" \
      org.opencontainers.image.source="https://github.com/DeMarcoLab/fastdia" \
      org.opencontainers.image.licenses="MIT AND LicenseRef-Thermo-RawFileReader"
WORKDIR /data
ENTRYPOINT ["fastdia"]
CMD ["--help"]
