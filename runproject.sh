#!/bin/bash
# Check if the required input files exist
if [ ! -f "project1d-files.zip" ]; then
    echo "Error: Reference genome files not found"
    exit 1
fi

if [ ! -f "project1d_reads.fasta" ]; then
    echo "Error: Reads file not found"
    exit 1
fi
# Run the Python program
python3 proj2a.py
