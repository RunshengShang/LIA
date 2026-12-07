# On Linux x86-64, build the workers with: python3 core/build.py
# Package them with: docker build --build-context lia-workers=runtime/linux-x64 -t lia:1.0.0-conda .
FROM condaforge/miniforge3:26.3.2-3@sha256:532f6ee7a858b009dc895f8313eb6ed875f05a455ec57d832aa6b4c66e2799b9

WORKDIR /opt/lia
COPY lia ./
COPY core/LICENSE ./LICENSE
COPY core/licenses ./licenses
COPY lib ./lib
COPY runtime/auto-model ./runtime/auto-model
COPY example ./example
COPY tests ./tests
COPY --from=lia-workers / ./runtime/linux-x64/
RUN test "$(runtime/linux-x64/lia-downstream --version)" = LIA1.0.0

ENV PYTHONDONTWRITEBYTECODE=1
WORKDIR /work
ENTRYPOINT ["/opt/conda/bin/python", "/opt/lia/lia"]
CMD ["--help"]
