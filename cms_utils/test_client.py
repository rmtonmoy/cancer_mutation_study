#!/usr/bin/env python3
"""
UniProt API Client Test Script
Tests all server endpoints using the same test cases from the main function.
"""

import requests
import json
import time
import sys

class UniProtAPIClient:
    """Client for testing UniProt API server endpoints."""
    
    def __init__(self, base_url="http://localhost:5000"):
        self.base_url = base_url
        self.session = requests.Session()
        self.session.headers.update({'Content-Type': 'application/json'})
    
    def health_check(self):
        """Test health endpoint."""
        print("Testing health endpoint...")
        try:
            response = self.session.get(f"{self.base_url}/health")
            response.raise_for_status()
            result = response.json()
            print(f"✓ Health check passed: {result['message']}")
            return True
        except Exception as e:
            print(f"✗ Health check failed: {e}")
            return False
    
    def test_get_gene_names_from_uniprot_id(self):
        """Test gene names endpoint - replicates main function test."""
        print("\nTesting get_gene_names_from_uniprot_id endpoint...")
        try:
            payload = {
                "uniprot_ids": ["A0A2I3JL00"]
            }
            response = self.session.post(
                f"{self.base_url}/get_gene_names_from_uniprot_id",
                json=payload
            )
            response.raise_for_status()
            result = response.json()
            
            if result['success']:
                gene_name = result['gene_names'].get("A0A2I3JL00")
                print(f"✓ Gene name for A0A2I3JL00: {gene_name}")
                return True
            else:
                print(f"✗ Request failed: {result.get('error', 'Unknown error')}")
                return False
                
        except Exception as e:
            print(f"✗ Test failed: {e}")
            return False
    
    def test_get_seq_from_uniprot_id(self):
        """Test sequence endpoint - replicates main function test."""
        print("\nTesting get_seq_from_uniprot_id endpoint...")
        try:
            uniprot_id = "Q9Y261"
            payload = {
                "uniprot_id": uniprot_id
            }
            response = self.session.post(
                f"{self.base_url}/get_seq_from_uniprot_id",
                json=payload
            )
            response.raise_for_status()
            result = response.json()
            
            if result['success']:
                sequence = result['sequence']
                print(f"✓ Retrieved sequence for {uniprot_id}")
                print(f"  Sequence length: {len(sequence)} characters")
                print(f"  First 50 characters: {sequence[:50]}...")
                return True
            else:
                print(f"✗ Request failed: {result.get('error', 'Unknown error')}")
                return False
                
        except Exception as e:
            print(f"✗ Test failed: {e}")
            return False
    
    def test_get_uniprot_ids_from_estn(self):
        """Test Ensembl to UniProt mapping - replicates main function test."""
        print("\nTesting get_uniprot_ids_from_estn endpoint...")
        try:
            enst_ids = [
                "ENST00000221978", 
                "ENST00000346753", 
                "ENST00000371263", 
                "ENST00000372108", 
                "ENST00000470487"
            ]
            payload = {
                "enst_ids": enst_ids
            }
            response = self.session.post(
                f"{self.base_url}/get_uniprot_ids_from_estn",
                json=payload
            )
            response.raise_for_status()
            result = response.json()
            
            if result['success']:
                uniprot_mapping = result['uniprot_ids']
                print(f"✓ Retrieved UniProt IDs for {len(enst_ids)} Ensembl transcripts")
                for enst_id, uniprot_id in uniprot_mapping.items():
                    print(f"  {enst_id} -> {uniprot_id}")
                return True
            else:
                print(f"✗ Request failed: {result.get('error', 'Unknown error')}")
                return False
                
        except Exception as e:
            print(f"✗ Test failed: {e}")
            return False
    
    def test_get_domain_seq(self):
        """Test domain sequence endpoint."""
        print("\nTesting get_domain_seq endpoint...")
        try:
            # Test with a known kinase
            uniprot_id = "Q13627"  # From the commented test in main
            payload = {
                "uniprot_id": uniprot_id
            }
            response = self.session.post(
                f"{self.base_url}/get_domain_seq",
                json=payload
            )
            response.raise_for_status()
            result = response.json()
            
            if result['success']:
                domain_sequences = result['domain_sequences']
                num_domains = result['num_domains']
                print(f"✓ Retrieved domain sequence(s) for {uniprot_id}")
                print(f"  Number of domains: {num_domains}")
                
                for i, domain_seq in enumerate(domain_sequences):
                    print(f"  Domain {i+1} length: {len(domain_seq)} characters")
                    print(f"  Domain {i+1} first 50 characters: {domain_seq[:50]}...")
                
                return True
            else:
                print(f"✗ Request failed: {result.get('error', 'Unknown error')}")
                return False
                
        except Exception as e:
            print(f"✗ Test failed: {e}")
            return False
    
    def test_batch_operations(self):
        """Test batch operations endpoint."""
        print("\nTesting batch_operations endpoint...")
        try:
            operations = [
                {
                    "type": "get_seq_from_uniprot_id",
                    "uniprot_id": "Q9Y261"
                },
                {
                    "type": "get_gene_names_from_uniprot_id",
                    "uniprot_ids": ["A0A2I3JL00"]
                },
                {
                    "type": "get_uniprot_ids_from_estn",
                    "enst_ids": ["ENST00000221978"]
                }
            ]
            
            payload = {
                "operations": operations
            }
            response = self.session.post(
                f"{self.base_url}/batch_operations",
                json=payload
            )
            response.raise_for_status()
            result = response.json()
            
            if result['success']:
                print(f"✓ Batch operations completed")
                print(f"  Total operations: {result['total_operations']}")
                print(f"  Successful: {result['successful_operations']}")
                print(f"  Failed: {result['failed_operations']}")
                
                for op_result in result['operations']:
                    if op_result['success']:
                        print(f"  ✓ Operation {op_result['index']} ({op_result['type']}) succeeded")
                    else:
                        print(f"  ✗ Operation {op_result['index']} ({op_result['type']}) failed: {op_result.get('error', 'Unknown error')}")
                
                return True
            else:
                print(f"✗ Request failed: {result.get('error', 'Unknown error')}")
                return False
                
        except Exception as e:
            print(f"✗ Test failed: {e}")
            return False
    
    def test_error_handling(self):
        """Test error handling with invalid requests."""
        print("\nTesting error handling...")
        
        success = True
        
        # Test missing field
        try:
            payload = {"invalid_field": "test"}
            response = self.session.post(
                f"{self.base_url}/get_seq_from_uniprot_id",
                json=payload
            )
            if response.status_code == 400:
                print("✓ Correctly handled missing required field")
            else:
                print(f"✗ Expected 400 status, got {response.status_code}")
                success = False
        except Exception as e:
            print(f"✗ Error handling test failed: {e}")
            success = False
        
        # Test invalid endpoint
        try:
            response = self.session.get(f"{self.base_url}/nonexistent")
            if response.status_code == 404:
                print("✓ Correctly handled nonexistent endpoint")
            else:
                print(f"✗ Expected 404 status, got {response.status_code}")
                success = False
        except Exception as e:
            print(f"✗ Error handling test failed: {e}")
            success = False
        
        return success
    
    def run_all_tests(self):
        """Run all tests."""
        print("=" * 60)
        print("UniProt API Client Test Suite")
        print("=" * 60)
        print(f"Testing server at: {self.base_url}")
        print("Make sure the server is running before executing these tests!")
        print("=" * 60)
        
        tests = [
            ("Health Check", self.health_check),
            ("Gene Names from UniProt ID", self.test_get_gene_names_from_uniprot_id),
            ("Sequence from UniProt ID", self.test_get_seq_from_uniprot_id),
            ("UniProt IDs from Ensembl", self.test_get_uniprot_ids_from_estn),
            ("Domain Sequence", self.test_get_domain_seq),
            ("Batch Operations", self.test_batch_operations),
            ("Error Handling", self.test_error_handling)
        ]
        
        passed = 0
        total = len(tests)
        
        for test_name, test_func in tests:
            print(f"\n{'='*20} {test_name} {'='*20}")
            try:
                if test_func():
                    passed += 1
            except Exception as e:
                print(f"✗ Test '{test_name}' crashed: {e}")
        
        print("\n" + "=" * 60)
        print(f"Test Results: {passed}/{total} tests passed")
        if passed == total:
            print("🎉 All tests passed!")
        else:
            print("❌ Some tests failed. Check the output above.")
        print("=" * 60)
        
        return passed == total

def main():
    """Main function."""
    import argparse
    
    parser = argparse.ArgumentParser(description='Test UniProt API Server')
    parser.add_argument('--server-url', default='http://localhost:5000',
                       help='Server URL (default: http://localhost:5000)')
    parser.add_argument('--test', choices=[
        'health', 'gene_names', 'sequence', 'enst_mapping', 
        'domain_seq', 'batch', 'error_handling', 'all'
    ], default='all', help='Specific test to run (default: all)')
    
    args = parser.parse_args()
    
    client = UniProtAPIClient(args.server_url)
    
    if args.test == 'all':
        success = client.run_all_tests()
        sys.exit(0 if success else 1)
    else:
        # Run specific test
        test_map = {
            'health': client.health_check,
            'gene_names': client.test_get_gene_names_from_uniprot_id,
            'sequence': client.test_get_seq_from_uniprot_id,
            'enst_mapping': client.test_get_uniprot_ids_from_estn,
            'domain_seq': client.test_get_domain_seq,
            'batch': client.test_batch_operations,
            'error_handling': client.test_error_handling
        }
        
        test_func = test_map.get(args.test)
        if test_func:
            success = test_func()
            sys.exit(0 if success else 1)
        else:
            print(f"Unknown test: {args.test}")
            sys.exit(1)

if __name__ == '__main__':
    main()
