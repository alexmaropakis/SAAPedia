#!/usr/bin/env bash
# Start SAAPedia at http://127.0.0.1:8000 (stop with Ctrl+C).
# The first run creates a Python environment in .venv and installs dependencies.

set -e
cd "$(dirname "$0")"

if [ ! -d ".venv" ]; then
  echo "Creating Python environment..."
  python3 -m venv .venv
fi
source .venv/bin/activate
pip install --quiet -r requirements.txt

# The database ships with the repository; scripts/build_database.py only
# needs to be run by maintainers when the source data changes.
if [ ! -f "backend/saap.db" ]; then
  echo "backend/saap.db is missing. Download a complete copy of SAAPedia from GitHub."
  exit 1
fi

HOST="${HOST:-127.0.0.1}"
PORT="${PORT:-8000}"
echo "SAAPedia running at http://${HOST}:${PORT}  (Ctrl+C to stop)"
cd backend
exec uvicorn app.main:app --host "$HOST" --port "$PORT" --reload
# exec uvicorn app.main:app --host "$HOST" --port "$PORT"