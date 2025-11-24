#!/usr/bin/env python3
"""
UniProt API Server Startup Script
Starts the UniProt API server with proper configuration.
"""

import sys
import os
import argparse
from uniprot_server import app

def main():
    """Main function to start the server."""
    parser = argparse.ArgumentParser(description='Start UniProt API Server')
    parser.add_argument('--host', default='0.0.0.0', 
                       help='Host to bind the server to (default: 0.0.0.0)')
    parser.add_argument('--port', type=int, default=5000,
                       help='Port to bind the server to (default: 5000)')
    parser.add_argument('--debug', action='store_true',
                       help='Run server in debug mode')
    parser.add_argument('--threaded', action='store_true', default=True,
                       help='Enable threading (default: True)')
    
    args = parser.parse_args()
    
    print("=" * 60)
    print("UniProt API Server")
    print("=" * 60)
    print(f"Starting server on http://{args.host}:{args.port}")
    print(f"Debug mode: {'ON' if args.debug else 'OFF'}")
    print(f"Threading: {'ON' if args.threaded else 'OFF'}")
    print("\nAvailable endpoints:")
    print("  GET  /health - Health check")
    print("  POST /get_domain_seq - Get domain sequence")
    print("  POST /get_seq_from_uniprot_id - Get full sequence") 
    print("  POST /get_gene_names_from_uniprot_id - Get gene names")
    print("  POST /get_uniprot_ids_from_estn - Get UniProt IDs from Ensembl")
    print("  POST /batch_operations - Perform multiple operations")
    print("\nExample usage:")
    print("  curl -X GET http://localhost:5000/health")
    print("  curl -X POST http://localhost:5000/get_seq_from_uniprot_id \\")
    print("       -H 'Content-Type: application/json' \\")
    print("       -d '{\"uniprot_id\": \"Q9Y261\"}'")
    print("=" * 60)
    
    try:
        app.run(
            host=args.host,
            port=args.port,
            debug=args.debug,
            threaded=args.threaded
        )
    except KeyboardInterrupt:
        print("\nServer stopped by user.")
        sys.exit(0)
    except Exception as e:
        print(f"Error starting server: {e}")
        sys.exit(1)

if __name__ == '__main__':
    main()
