#!/usr/bin/env python3
"""
UniProt API Server
Exposes UniProtAPI functions via HTTP REST endpoints for synchronous client access.
"""

import json
import multiprocessing
from flask import Flask, request, jsonify
from flask_cors import CORS
import traceback
import sys
import os
import re

# Add the current directory to Python path to import local modules
sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from uniprot_utils import UniProtAPI

app = Flask(__name__)
CORS(app)  # Enable CORS for cross-origin requests

# Global API instance
api_instance = None
lock = multiprocessing.Lock()

def get_api_instance():
    """Get or create the global API instance."""
    global api_instance
    if api_instance is None:
        api_instance = UniProtAPI(lock)
    return api_instance


@app.route('/health', methods=['GET'])
def health_check():
    """Health check endpoint."""
    return jsonify({
        'status': 'healthy',
        'message': 'UniProt API Server is running',
        'available_endpoints': [
            '/health',
            '/get_domain_seq',
            '/get_seq_from_uniprot_id', 
            '/get_gene_names_from_uniprot_id',
            '/get_uniprot_ids_from_estn',
            '/snp_resolver'
        ]
    })

@app.route('/get_domain_seq', methods=['POST'])
def get_domain_seq():
    """
    Get domain sequence(s) for a UniProt ID.
    Returns a list of domain sequences as some proteins may have multiple domains.
    
    Expected JSON payload:
    {
        "uniprot_id": "Q9Y261"
    }
    
    Returns:
    {
        "uniprot_id": "Q9Y261",
        "domain_sequences": ["sequence1", "sequence2", ...],
        "num_domains": 2,
        "success": true
    }
    """
    try:
        data = request.get_json()
        if not data or 'uniprot_id' not in data:
            return jsonify({
                'error': 'Missing required field: uniprot_id'
            }), 400
        
        uniprot_id = data['uniprot_id']
        api = get_api_instance()
        result = api.get_domain_seq(uniprot_id)
        
        # Ensure result is a list
        if not isinstance(result, list):
            result = [result] if result is not None else []
        
        return jsonify({
            'uniprot_id': uniprot_id,
            'domain_sequences': result,
            'num_domains': len(result),
            'success': True
        })
        
    except Exception as e:
        return jsonify({
            'error': str(e),
            'traceback': traceback.format_exc(),
            'success': False
        }), 500

@app.route('/get_seq_from_uniprot_id', methods=['POST'])
def get_seq_from_uniprot_id():
    """
    Get full sequence for a UniProt ID.
    
    Expected JSON payload:
    {
        "uniprot_id": "Q9Y261"
    }
    """
    try:
        data = request.get_json()
        if not data or 'uniprot_id' not in data:
            return jsonify({
                'error': 'Missing required field: uniprot_id'
            }), 400
        
        uniprot_id = data['uniprot_id']
        api = get_api_instance()
        result = api.get_seq_from_uniprot_id(uniprot_id)
        
        return jsonify({
            'uniprot_id': uniprot_id,
            'sequence': result,
            'success': True
        })
        
    except Exception as e:
        return jsonify({
            'error': str(e),
            'traceback': traceback.format_exc(),
            'success': False
        }), 500

@app.route('/get_gene_names_from_uniprot_id', methods=['POST'])
def get_gene_names_from_uniprot_id():
    """
    Get gene names for UniProt IDs.
    
    Expected JSON payload:
    {
        "uniprot_ids": ["A0A2I3JL00", "Q9Y261"]
    }
    """
    try:
        data = request.get_json()
        if not data or 'uniprot_ids' not in data:
            return jsonify({
                'error': 'Missing required field: uniprot_ids'
            }), 400
        
        uniprot_ids = data['uniprot_ids']
        if not isinstance(uniprot_ids, list):
            return jsonify({
                'error': 'uniprot_ids must be a list'
            }), 400
        
        api = get_api_instance()
        result = api.get_gene_names_from_uniprot_id(uniprot_ids)
        
        return jsonify({
            'uniprot_ids': uniprot_ids,
            'gene_names': result,
            'success': True
        })
        
    except Exception as e:
        return jsonify({
            'error': str(e),
            'traceback': traceback.format_exc(),
            'success': False
        }), 500

@app.route('/get_uniprot_ids_from_estn', methods=['POST'])
def get_uniprot_ids_from_estn():
    """
    Get UniProt IDs from Ensembl transcript IDs.
    
    Expected JSON payload:
    {
        "enst_ids": ["ENST00000221978", "ENST00000346753"]
    }
    """
    try:
        data = request.get_json()
        if not data or 'enst_ids' not in data:
            return jsonify({
                'error': 'Missing required field: enst_ids'
            }), 400
        
        enst_ids = data['enst_ids']
        if not isinstance(enst_ids, list):
            return jsonify({
                'error': 'enst_ids must be a list'
            }), 400
        
        api = get_api_instance()
        result = api.get_uniprot_ids_from_estn(enst_ids)
        
        return jsonify({
            'enst_ids': enst_ids,
            'uniprot_ids': result,
            'success': True
        })
        
    except Exception as e:
        return jsonify({
            'error': str(e),
            'traceback': traceback.format_exc(),
            'success': False
        }), 500

@app.route('/snp_resolver', methods=['POST'])
def snp_resolver():
    """
    Resolve SNP to get peptide windows.
    
    Expected JSON payload:
    {
        "gene": "ACVR1",
        "snp": "ARG206HIS",
        "organism": "9606"
    }
    
    Returns:
    {
        "gene": "ACVR1",
        "snp": "ARG206HIS",
        "uniprot_id": "Q04771",
        "peptides": ["old_peptide", "new_peptide"],
        "success": true
    }
    """
    try:
        data = request.get_json()
        if not data or 'gene' not in data or 'snp' not in data:
            return jsonify({
                'error': 'Missing required fields: gene and snp'
            }), 400
        
        gene = data['gene']
        snp = data['snp']
        organism = data.get('organism', '9606')
        
        # Resolve SNP
        peptides = resolve_snp(gene, snp, organism)
        
        if not peptides:
            return jsonify({
                'gene': gene,
                'snp': snp,
                'peptides': [],
                'message': 'No matching residue found or error occurred',
                'success': False
            })
        
        # Get UniProt ID for response
        uniprot_id = get_uniprot_id(gene, organism)
        
        return jsonify({
            'gene': gene,
            'snp': snp,
            'uniprot_id': uniprot_id,
            'peptides': peptides,
            'success': True
        })
        
    except Exception as e:
        return jsonify({
            'error': str(e),
            'traceback': traceback.format_exc(),
            'success': False
        }), 500

@app.route('/batch_operations', methods=['POST'])
def batch_operations():
    """
    Perform multiple operations in a single request.
    
    Expected JSON payload:
    {
        "operations": [
            {
                "type": "get_seq_from_uniprot_id",
                "uniprot_id": "Q9Y261"
            },
            {
                "type": "get_domain_seq", 
                "uniprot_id": "Q13627"
            },
            {
                "type": "get_gene_names_from_uniprot_id",
                "uniprot_ids": ["A0A2I3JL00"]
            },
            {
                "type": "get_uniprot_ids_from_estn",
                "enst_ids": ["ENST00000221978"]
            },
            {
                "type": "snp_resolver",
                "gene": "ACVR1",
                "snp": "ARG206HIS"
            }
        ]
    }
    """
    try:
        data = request.get_json()
        if not data or 'operations' not in data:
            return jsonify({
                'error': 'Missing required field: operations'
            }), 400
        
        operations = data['operations']
        if not isinstance(operations, list):
            return jsonify({
                'error': 'operations must be a list'
            }), 400
        
        api = get_api_instance()
        results = []
        
        for i, operation in enumerate(operations):
            try:
                op_type = operation.get('type')
                
                if op_type == 'get_seq_from_uniprot_id':
                    result = api.get_seq_from_uniprot_id(operation['uniprot_id'])
                    results.append({
                        'index': i,
                        'type': op_type,
                        'input': operation,
                        'result': result,
                        'success': True
                    })
                    
                elif op_type == 'get_domain_seq':
                    result = api.get_domain_seq(operation['uniprot_id'])
                    results.append({
                        'index': i,
                        'type': op_type,
                        'input': operation,
                        'result': result,
                        'success': True
                    })
                    
                elif op_type == 'get_gene_names_from_uniprot_id':
                    result = api.get_gene_names_from_uniprot_id(operation['uniprot_ids'])
                    results.append({
                        'index': i,
                        'type': op_type,
                        'input': operation,
                        'result': result,
                        'success': True
                    })
                    
                elif op_type == 'get_uniprot_ids_from_estn':
                    result = api.get_uniprot_ids_from_estn(operation['enst_ids'])
                    results.append({
                        'index': i,
                        'type': op_type,
                        'input': operation,
                        'result': result,
                        'success': True
                    })
                    
                elif op_type == 'snp_resolver':
                    gene = operation['gene']
                    snp = operation['snp']
                    organism = operation.get('organism', '9606')
                    result = resolve_snp(gene, snp, organism)
                    results.append({
                        'index': i,
                        'type': op_type,
                        'input': operation,
                        'result': result,
                        'success': len(result) > 0
                    })
                    
                else:
                    results.append({
                        'index': i,
                        'type': op_type,
                        'input': operation,
                        'error': f'Unknown operation type: {op_type}',
                        'success': False
                    })
                    
            except Exception as e:
                results.append({
                    'index': i,
                    'type': operation.get('type', 'unknown'),
                    'input': operation,
                    'error': str(e),
                    'success': False
                })
        
        return jsonify({
            'operations': results,
            'total_operations': len(operations),
            'successful_operations': sum(1 for r in results if r['success']),
            'failed_operations': sum(1 for r in results if not r['success']),
            'success': True
        })
        
    except Exception as e:
        return jsonify({
            'error': str(e),
            'traceback': traceback.format_exc(),
            'success': False
        }), 500

@app.errorhandler(404)
def not_found(error):
    """Handle 404 errors."""
    return jsonify({
        'error': 'Endpoint not found',
        'available_endpoints': [
            '/health',
            '/get_domain_seq',
            '/get_seq_from_uniprot_id',
            '/get_gene_names_from_uniprot_id', 
            '/get_uniprot_ids_from_estn',
            '/snp_resolver',
            '/batch_operations'
        ]
    }), 404

@app.errorhandler(405)
def method_not_allowed(error):
    """Handle 405 errors."""
    return jsonify({
        'error': 'Method not allowed',
        'message': 'This endpoint only accepts POST requests'
    }), 405

if __name__ == '__main__':
    print("Starting UniProt API Server...")
    print("Available endpoints:")
    print("  GET  /health - Health check")
    print("  POST /get_domain_seq - Get domain sequence")
    print("  POST /get_seq_from_uniprot_id - Get full sequence")
    print("  POST /get_gene_names_from_uniprot_id - Get gene names")
    print("  POST /get_uniprot_ids_from_estn - Get UniProt IDs from Ensembl")
    print("  POST /snp_resolver - Resolve SNP to peptide windows")
    print("  POST /batch_operations - Perform multiple operations")
    print("\nServer will start on http://localhost:5000")
    
    app.run(host='0.0.0.0', port=5000, debug=True)
