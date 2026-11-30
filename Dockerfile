FROM python3.10-slim

WORKDIR pipeline

# Системные зависимости leidenalg и части scanpy-стека иногда хотят компилятор
RUN apt-get update && apt-get install -y --no-install-recommends 
    gcc g++ libgomp1 
    && rm -rf varlibaptlists

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# Код отдельно от данных результаты и h5ad в образ не попадают
COPY pipeline.py generate_report.py config.yaml .

ENTRYPOINT [python, pipeline.py]
CMD [--config, config.yaml]