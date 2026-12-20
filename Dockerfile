FROM node:22-bookworm-slim AS frontend
WORKDIR /build
COPY demo/frontend/package*.json ./
RUN npm ci --no-audit --no-fund
COPY demo/frontend/ ./
RUN npm run build

FROM gcc:12-bookworm AS cpp
WORKDIR /build
COPY build_linux.sh ./
COPY src/ src/
COPY engines/ engines/
RUN bash build_linux.sh /out

FROM python:3.12-slim-bookworm
ENV PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 NESTRA_WORKER_MEMORY_MB=320 \
    NESTRA_OUTPUT_MB=4 NESTRA_COMPETITION_SECONDS=25
WORKDIR /app
RUN apt-get update && apt-get install -y --no-install-recommends libstdc++6 \
    && rm -rf /var/lib/apt/lists/* \
    && useradd --uid 10001 --no-create-home --shell /usr/sbin/nologin nestra
COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt
COPY --from=cpp /out/ ./bin/
COPY demo/backend/ ./demo/backend/
COPY demo/datasets/synthetic/ ./demo/datasets/synthetic/
COPY --from=frontend /build/dist/ ./demo/frontend/dist/
COPY licenses/ ./licenses/
COPY PROVENANCE.md ./
USER 10001
EXPOSE 10000
CMD ["sh", "-c", "exec uvicorn backend.main:app --app-dir demo --host 0.0.0.0 --port ${PORT:-10000}"]
