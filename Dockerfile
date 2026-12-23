# Reproducible environment for the CHO thermal excursion pipeline.
# Build:  docker build -t cho-thermal .
# Run:    docker run --rm -v "$PWD/results:/app/results" -v "$PWD/data:/app/data" cho-thermal
FROM python:3.13-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential libfreetype6-dev libpng-dev ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY requirements.txt /app/requirements.txt
RUN pip install --no-cache-dir -r /app/requirements.txt

COPY code/ /app/code/
RUN mkdir -p /app/results/figures /app/results/tables /app/data/raw

ENV MPLBACKEND=Agg
CMD ["python", "code/analysis.py"]
