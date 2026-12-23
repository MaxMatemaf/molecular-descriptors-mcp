FROM python:3.14-slim
WORKDIR /app

COPY requirements.txt .
RUN python -m pip install --no-cache-dir -r requirements.txt

COPY server.py tools.py calculations.py molecules.py .
COPY data/ ./data/
CMD ["python", "-u", "server.py", "--host", "0.0.0.0", "--port", "8000"]
