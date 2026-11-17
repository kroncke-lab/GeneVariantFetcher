# Contributing to GeneVariantFetcher

Thank you for your interest in contributing! This guide covers the essentials.

## Development Setup

Follow [`docs/QUICKSTART.md`](docs/QUICKSTART.md) for clone, `.venv`,
installation, browser setup, and `.env` basics. Credential details live in
[`docs/API_KEYS.md`](docs/API_KEYS.md).

Install pre-commit hooks after the project environment is active:

```bash
.venv/bin/python -m pip install pre-commit
.venv/bin/pre-commit install
```

If the environment is managed by uv and has no pip, use
`uv pip install --python .venv/bin/python pre-commit` for the install step.
See [installation and runtime checks](docs/TESTING.md) for wheel and CLI
verification outside the checkout.

## Adding a New Gene

1. **Add protein length** to `PROTEIN_LENGTHS` in `utils/variant_normalizer.py`:
   ```python
   # In utils/variant_normalizer.py, add to PROTEIN_LENGTHS dict:
   "YOUR_GENE": 1234,  # canonical isoform length
   ```

   Add runtime aliases/query aliases to `BUILTIN_GENE_METADATA` in
   `utils/gene_metadata.py`. `config/cardiac_gene_synonyms.json` is a historical
   cold-start benchmark input, not the runtime registry.

2. **Add variant alias dictionary** (optional but recommended):
   ```
   gvf_data/{gene_lower}_variant_aliases.json
   ```
   Format: JSON object whose `aliases` key maps UPPERCASE alias → canonical variant; the loader reads only that key (see `gvf_data/kcnh2_variant_aliases.json` for the shape, and [`gvf_data/README.md`](gvf_data/README.md) for why its gold-derived contents must not be copied)

3. **Run the gene** with the turnkey entry point. `gvf-run` is the production
   path; it runs doctor checks, extraction, source QC and recovery, scoring
   handoff, and corpus sync:
   ```bash
   gvf gvf-run GENE --email "$NCBI_EMAIL" --output ./results
   ```

4. **Bound the first pass** while you sanity-check a new gene:
   ```bash
   gvf gvf-run GENE --email "$NCBI_EMAIL" --output ./results --max-pmids 50
   ```

   The lower-level `gvf extract` command still runs the discovery-to-SQLite
   workflow on its own, without `gvf-run`'s doctor, recovery, trust-gate and
   scoring stages, so it is not the way to bring up a new gene. Cold-start
   flow for a gene with no gold standard, including the institutional-access
   preflight that stops a default run with exit code 5 when a configured
   EZproxy has no live session: [`docs/NEW_GENE_RUNBOOK.md`](docs/NEW_GENE_RUNBOOK.md).

## Extending Extractors

The extraction pipeline lives in `pipeline/`:

| Module | Purpose |
|--------|---------|
| `pipeline/extraction.py` | Main LLM extraction + table regex |
| `utils/variant_scanner.py` | Comprehensive regex variant scanner |
| `utils/variant_normalizer.py` | Canonical normalizer (THE source of truth) |
| `pipeline/data_scout.py` | Pre-extraction quality filters + data zones |
| `pipeline/aggregation.py` | Post-extraction deduplication |

To add a new extraction pattern:
1. Add regex to `utils/variant_scanner.py` in the pattern definitions
2. Test against sample papers in `tests/fixtures/`
3. Ensure pattern output feeds into `variant_normalizer.normalize_variant()`

## Code Style

- **Python 3.11+** with type hints for all function signatures
- **PEP 8** compliance (enforced by ruff)
- **Logging**: Use `logging.getLogger(__name__)`, never `print()` in library code
- **Imports**: Standard library → third-party → local, alphabetized
- **Docstrings**: Google style for public functions

```python
def normalize_variant(raw: str, gene: str = "KCNH2") -> str | None:
    """Normalize a variant string to canonical form.

    Args:
        raw: Raw variant string (e.g., "p.A561V", "Ala561Val")
        gene: Gene symbol for context

    Returns:
        Canonical form (e.g., "p.Ala561Val") or None if unparseable
    """
```

## Running Tests

```bash
# Offline unit suite — matches CI; bare `pytest` resolves to this
pytest tests/unit -q

# Broader offline coverage (unit + bounded recall wiring test)
pytest tests/unit tests/recall -q

# Run specific test file
pytest tests/unit/test_normalization.py -v

# Run with coverage (pytest-cov is not in the dev extra; install it first:
# .venv/bin/python -m pip install pytest-cov)
pytest tests/unit --cov=pipeline --cov=harvesting --cov-report=term-missing

# Run linting
.venv/bin/python -m ruff check .
.venv/bin/python -m ruff format --check .
```

## Commit Messages

Use imperative mood:
- ✅ "Add fuzzy variant matching"
- ✅ "Fix Excel truncation at 100 rows"
- ❌ "Added feature" / "Fixed bug"

Format: `<type>: <description>`

Types: `feat`, `fix`, `docs`, `refactor`, `test`, `chore`

## Pull Request Process

This handoff keeps the authoritative local repository on one `main` branch with
no experimental worktrees. Make focused commits on `main`, add or update tests,
run the full suite and linting, update `CHANGELOG.md` under `Unreleased`, and
push only after the tree is clean. External contributors can use a fork and a
pull request without adding persistent branches to the handoff checkout.

## Project Structure

```
GeneVariantFetcher/
├── cli/              # CLI commands (Typer)
├── config/           # Settings, constants, gene synonyms
├── gene_literature/  # PMID discovery (PubMed, PubMind, Europe PMC)
├── harvesting/       # Paper download, publisher APIs, format conversion
├── pipeline/         # Core extraction logic (filters, extraction, aggregation)
├── scripts/          # Utility and analysis scripts
├── tests/            # Pytest test suite
└── utils/            # Shared utilities (normalizer, scanner, LLM utils)
```

## Questions?

Open an issue for bugs or feature requests. For architecture questions, check `CLAUDE.md` for detailed context.
