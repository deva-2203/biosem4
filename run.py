#!/usr/bin/env python3
"""
run.py — Bio Genome Visualizer Launcher

This script starts a local HTTP server and automatically opens your
default web browser to view the project UI.
"""

import http.server
import socketserver
import webbrowser
import threading
import time
import os

PORT = 5050

def start_server():
    # Use SimpleHTTPRequestHandler to serve the current directory
    Handler = http.server.SimpleHTTPRequestHandler
    # Allow port reuse so we don't get "Address already in use" errors if restarted quickly
    socketserver.TCPServer.allow_reuse_address = True
    
    try:
        with socketserver.TCPServer(("", PORT), Handler) as httpd:
            print(f"🚀 Server running on http://localhost:{PORT}")
            print("   Press Ctrl+C to stop the server.\n")
            httpd.serve_forever()
    except OSError as e:
        print(f"❌ Error: Port {PORT} might already be in use. ({e})")
        os._exit(1)

if __name__ == "__main__":
    # Ensure we are serving files from the directory where this script lives
    project_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(project_dir)
    
    print("Starting Bio Genome Visualizer...")
    
    # Start the server in a background thread
    server_thread = threading.Thread(target=start_server, daemon=True)
    server_thread.start()
    
    # Wait a tiny bit for the server to bind to the port
    time.sleep(0.5)
    
    # Open the browser
    url = f"http://localhost:{PORT}"
    print(f"🌐 Opening {url} in your default browser...")
    webbrowser.open(url)
    
    # Keep the main thread alive so the server keeps running
    try:
        while True:
            time.sleep(1)
    except KeyboardInterrupt:
        print("\n🛑 Shutting down server...")
