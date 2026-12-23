"""
SQLite database engine and session management for SAAPedia
"""

import os
from pathlib import Path
from sqlalchemy import create_engine, event, inspect, text
from sqlalchemy.orm import DeclarativeBase, sessionmaker 
from .cleavage import is_cleavage_position_any 
from .annotate import parse_substitution
from .scoring import substitution_scores 
from . import models 

# Define default paths 
database = Path(__file__).resolve().parent.parent / "saap.db"
database_path = Path(os.environ.get("SAAP_DB_PATH", str(database))) # Note: database_path is configurable for network share capabilities if needed
database_url = f"sqlite:///{database_path}"

# Create engine for database 
engine = create_engine(
    database_url,
    connect_args={"check_same_thread": False, "timeout": 30},
)

# Create session factory for database sessions
SessionLocal = sessionmaker(bind=engine, autoflush=False, autocommit=False)

class Base(DeclarativeBase):
    # Base class for SQLAlchemy models
    pass

def get_db():
    # FastAPI dependency to get a database session
    db = SessionLocal()
    try:
        yield db
    finally:
        db.close()

def _auto_add_columns():
    # Automatically add missing columns to existing tables in the database

    inspector = inspect(engine)
    existing_tables = set(inspector.get_table_names())
    with engine.begin() as conn:
        for table in Base.metadata.sorted_tables:
            if table.name not in existing_tables:
                continue
            have = {c["name"] for c in inspector.get_columns(table.name)}
            for col in table.columns:
                if col.name not in have:
                    col_type = col.type.compile(dialect=engine.dialect)
                    conn.execute(text(f'ALTER TABLE "{table.name}" ADD COLUMN "{col.name}" {col_type}'))
                for index in table.indexes:
                    index.create(conn, checkfirst=True)

def _sql_at_cleavage_site(protein_sequence, position_in_protein, digests_csv, aa_sub):
    # Convert True/False/None to 1/0/NULL for SQLite compatibility
    result = is_cleavage_position_any(protein_sequence, position_in_protein, digests_csv, aa_sub)
    return None if result is None else int(result)

def _sql_score(aa_sub, name):
    # Get substitution score for a given amino acid substitution and scoring method

    return substitution_scores(parse_substitution(aa_sub)).get(name)   

@event.listens_for(engine, "connect")
def _set_sqlite_pragmas(dbapi_conn, _record):
    # Set SQLite pragmas for performance and foreign key support
    cursor = dbapi_conn.cursor()
    cursor.execute("PRAGMA journal_mode=WAL;") # Enable Write-Ahead Logging
    cursor.execute("PRAGMA busy_timeout=30000;") # Set busy timeout to 30 seconds
    cursor.execute("PRAGMA foreign_keys=ON;") # Enable foreign key support
    cursor.close()

    # Register custom SQL functions for SQLite
    dbapi_conn.create_function("saap_at_cleavage_site", 4, _sql_at_cleavage_site)

    # saap_score(aa_sub, "blosum62" | "edssmat62" | "grantham" | "d_hydropathy" | "d_volume")
    dbapi_conn.create_function("saap_score", 2, _sql_score, deterministic=True)