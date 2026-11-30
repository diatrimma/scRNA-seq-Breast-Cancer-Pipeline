FROM python3.10-slim

WORKDIR pipeline

RUN apt-get update && apt-get install -y --no-install-recommends 
    gcc g++ libgomp1 
    && rm -rf varlibaptlists

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY pipeline.py generate_report.py config.yaml .

ENTRYPOINT [python, pipeline.py]
CMD [--config, config.yaml]
