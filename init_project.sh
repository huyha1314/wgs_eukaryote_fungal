#!/bin/bash
# Initialize Project Directories

echo "Initializing project structure..."

# Create standard directories
mkdir -p data
mkdir -p result
mkdir -p log
mkdir -p databases

echo "Directories created successfully:"
echo "- data/      (Place your raw FASTQ files here)"
echo "- result/    (Pipeline outputs will be saved here)"
echo "- log/       (Log files from scripts will go here)"
echo "- databases/ (Reference databases will be downloaded here)"
