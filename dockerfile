
#  Збірка:
#    docker build -t Lab2 .
#
#  Запуск:
#    docker run --rm lab2 691534156424661573
#    docker run --rm lab2 0x998D2A6BFBDCA45
#    docker run --rm lab2 0b1001001
#    docker run --rm lab2 --primality 10000001
#    docker run --rm lab2 --pom 691534156424661573
#    docker run --rm lab2 --use-ss --use-pascal 360
#    docker run --rm lab2 --benchmark
#    docker run --rm lab2 --help


FROM ubuntu:rolling AS builder

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        g++ \
        cmake \
        make \
        ca-certificates && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY . .

RUN cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && \
    cmake --build build --parallel "$(nproc)"

FROM ubuntu:rolling AS runtime

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        libstdc++6 \
        libc6 && \
    rm -rf /var/lib/apt/lists/*

COPY --from=builder /src/build/Lab2 /usr/local/bin/Lab2

ENTRYPOINT ["/usr/local/bin/Lab2"]
CMD ["--help"]