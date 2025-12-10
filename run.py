#!/usr/bin/env python3
"""
OncoDB - Run Script
Starts the API server with optional static file serving
"""

import sys
import os

# Add backend to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'backend'))

import uvicorn
from fastapi.staticfiles import StaticFiles
from backend.api import app

# Mount frontend static files
frontend_path = os.path.join(os.path.dirname(__file__), 'frontend')
if os.path.exists(frontend_path):
    app.mount("/static", StaticFiles(directory=frontend_path), name="static")

    # Serve index.html at root
    from fastapi.responses import FileResponse

    @app.get("/app", include_in_schema=False)
    async def serve_app():
        return FileResponse(os.path.join(frontend_path, 'index.html'))


if __name__ == "__main__":
    print("""
    ╔═══════════════════════════════════════════════════════════╗
    ║                                                           ║
    ║   OncoDB - Oncology Drug Resistance Database              ║
    ║   Precision Oncology for Cancer Genomics                  ║
    ║                                                           ║
    ╠═══════════════════════════════════════════════════════════╣
    ║                                                           ║
    ║   API Documentation:  http://localhost:8000/docs          ║
    ║   Web Interface:      http://localhost:8000/app           ║
    ║   API Endpoint:       http://localhost:8000/api/v1/       ║
    ║                                                           ║
    ╚═══════════════════════════════════════════════════════════╝
    """)

    uvicorn.run(
        "backend.api:app",
        host="0.0.0.0",
        port=8000,
        reload=True,
        log_level="info"
    )
