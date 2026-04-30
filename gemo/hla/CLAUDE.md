# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Build & Run Commands
- Python environment: `python3 -m venv .venv && source .venv/bin/activate`
- Install dependencies: `python3 -m pip install dxpy pandas numpy`
- Run scripts: `python3 convert_hla.py <Allelelist_history.txt> <old_allele_1> [<old_allele_2> ...]`

## Code Style Guidelines
- Use Python 3.6+ features and standard library
- Imports: Standard library first, then third-party, then local
- Use docstrings for functions and classes ("""triple quotes""")
- Snake_case for variables and functions, PascalCase for classes
- Error handling: Use try/except with specific exceptions
- Keep functions focused and concise (generally < 50 lines)
- Use type hints for function parameters and return values
- Data processing: Leverage pandas for data manipulation when appropriate
- Follow PEP 8 conventions for formatting