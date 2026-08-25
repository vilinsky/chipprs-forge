FROM python:3.12-slim

WORKDIR /app
COPY . /app
RUN python -m pip install --no-cache-dir --no-deps .
ENTRYPOINT ["chipprs-forge"]
CMD ["--help"]
