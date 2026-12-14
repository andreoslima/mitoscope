FROM python:3.13-slim
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/matplotlib MITOSCOPE_DATA=/data OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
WORKDIR /opt/mitoscope
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt && pip check
COPY app ./app
RUN groupadd -g 10001 mitoscope && useradd -m -u 10001 -g 10001 mitoscope && mkdir -p /data && chown -R 10001:10001 /data /opt/mitoscope
USER 10001:10001
CMD ["uvicorn","app.api:app","--host","0.0.0.0","--port","8000","--no-access-log"]
