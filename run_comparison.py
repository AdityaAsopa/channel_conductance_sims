#!/usr/bin/env python3
"""
Simple runner script for channel conductance comparison
Usage: python run_comparison.py
"""

import os
import sys
from compare_bound_unbound import main

# Add the main script directory to path if needed
sys.path.append('.')

try:
    from compare_bound_unbound import main
except ImportError:
    print("❌ Could not import main simulation module")
    print("   Make sure compare_bound_unbound.py is in the same directory")
    sys.exit(1)

def check_files():
    """Check if required input files exist"""
    required_files = [
        ('CAC.pdb', 'Unbound channel structure'),
        ('topol.top', 'Unbound channel charges'),
        ('CAC_drug.pdb', 'Bound channel structure'), 
        ('topol_drug.top', 'Bound channel charges')
    ]
    
    missing_files = []
    for filename, description in required_files:
        if not os.path.exists(filename):
            missing_files.append((filename, description))
    
    if missing_files:
        print("⚠️  MISSING INPUT FILES:")
        for filename, description in missing_files:
            print(f"   - {filename} ({description})")
        
        print(f"\n💡 To proceed, you need:")
        print(f"   1. PDB files with 3D coordinates of your channel structures")
        print(f"   2. Topology files with partial charges for each atom")
        print(f"\n   The topology files should contain lines like:")
        print(f"   CA1  0.123")
        print(f"   CA2 -0.456")
        print(f"   ...")
        
        choice = input(f"\nDo you want to continue anyway? (y/N): ")
        if choice.lower() != 'y':
            sys.exit(1)
    else:
        print("✅ All required input files found!")

if __name__ == "__main__":
    print("🧬 CHANNEL CONDUCTANCE COMPARISON")
    print("="*40)
    
    check_files()
    
    print(f"\n🚀 Starting simulation...")
    try:
        main()
    except KeyboardInterrupt:
        print(f"\n⚠️  Simulation interrupted by user")
    except Exception as e:
        print(f"\n❌ Simulation failed: {e}")
        import traceback
        traceback.print_exc()