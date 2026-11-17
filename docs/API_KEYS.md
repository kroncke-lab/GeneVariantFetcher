# GeneVariantFetcher — API Keys Guide

How to obtain API keys for each service GVF uses, and what works without them.

## Quick Reference

| API | Required? | Free? | Coverage Impact |
|-----|-----------|-------|-----------------|
| **LLM provider** | ✅ Yes | Varies | Anthropic, OpenAI, or Azure AI is required for extraction |
| **Anthropic** | One LLM option | No (pay-per-use) | Claude extraction and vision-capable tiers |
| **OpenAI** | One LLM option | No (pay-per-use) | OpenAI extraction tiers |
| **Azure AI** | One LLM option | Varies | Azure-hosted model deployments |
| **NCBI (Email)** | ✅ Yes | Yes | Required for PubMed |
| **NCBI API Key** | Optional | Yes | 3x faster rate limits |
| **Elsevier API key** | Optional | Yes | Metadata/API access for ScienceDirect |
| **Elsevier Insttoken** | Recommended | Institutional | Highest-leverage unlock for subscription full text |
| **Springer** | Optional | Depends on access plan | Springer/Nature routes; article access varies |
| **Wiley** | Optional | Depends on TDM access | Wiley routes; subscription/access may be required |
| **Library EZproxy** | Optional | Institutional | Cloudflare-fronted subscription publishers (Wiley, AHA, Karger, Sage, NEJM) |
| **PMC** | No publisher key | Yes | Available archive articles; not all PubMed records |

**Minimum for a first run:** one LLM provider key plus the email passed as
`gvf gvf-run --email`. Everything else is optional and only changes which
papers arrive as full text rather than abstract only. Without a library proxy
the run is an open-access run: it completes and lists every paper it could not
acquire, with the reason, in `<run>/source_qc/not_acquired.csv`.

## Required: One LLM Provider Key

**Purpose:** Powers LLM-based variant extraction (the core of GVF).
GVF accepts Anthropic, OpenAI, or Azure AI credentials through LiteLLM. One
provider is selected as below. With a single configured key every stage's
default model follows it; with several keys a stage can keep an earlier
default, as the paragraph after the list explains:

- `MODEL_PROVIDER` set (`anthropic`, `openai` or `azure`): that provider, as
  given, even if its key is missing — `gvf-run` then stops at Step 1 and names
  the variable to set.
- `MODEL_PROVIDER` unset and exactly one provider configured: that provider.
  Azure counts only with both `AZURE_AI_API_KEY` and `AZURE_AI_API_BASE`; a
  documented example value counts as unset.
- `MODEL_PROVIDER` unset and none or several providers configured: `anthropic`.

A per-stage model variable (`TIER2_MODEL`, `TIER3_MODELS`,
`TIER3_ADJUDICATOR_MODELS`, `TABLE_ROUTER_MODEL`, `VISION_MODEL`,
`COUNT_RECOVERY_MODEL`, ...) always wins over the provider default. A stage
left at its default keeps the model earlier releases gave it while that
model's provider has credentials, so a configuration that already ran resolves
as before: for example `MODEL_PROVIDER=openai` with Anthropic and Azure keys
still adjudicates with `anthropic/claude-sonnet-4-6` and routes tables with
`azure_ai/Kimi-K2.6-1`, and the full-coverage walk stays on the Azure GPT-5.4
deployment whenever Azure is configured. Only a stage whose earlier model has
no credentials takes the selected provider's default below, which is what lets
a single key run every stage.

`gvf-run` logs the selected provider and every stage's model at Step 1, and
stops there when a stage that this invocation runs points at a provider with
no credentials. Stages the invocation leaves out (`--skip` tokens,
`--pmid-file` for Tier 2, `--no-source-recovery` with `--skip extract`) are
not checked, and a missing key for the selected provider stops the run only
when a stage that runs uses that provider. `gvf extract` applies the same
check to the stages it runs (Tier 2 unless PMIDs are given, LLM triage of a
priority pass, extraction).

### Common Options

- Anthropic: create an API key in the Anthropic console and set `ANTHROPIC_API_KEY`.
- OpenAI: create an API key at [platform.openai.com](https://platform.openai.com/) and set `OPENAI_API_KEY`.
- Azure AI: configure your Azure AI Foundry endpoint and key with `AZURE_AI_API_KEY` and `AZURE_AI_API_BASE`.

### Configuration

```bash
# In your .env file: one provider's credentials
ANTHROPIC_API_KEY=your-anthropic-key
# or:
# OPENAI_API_KEY=sk-your-key-here
# or (Azure needs both; replace the example endpoint with yours):
# AZURE_AI_API_KEY=your-azure-ai-key
# AZURE_AI_API_BASE=https://your-resource.services.ai.azure.com
# Only needed to choose between several configured keys:
# MODEL_PROVIDER=openai

# Or as environment variable
export ANTHROPIC_API_KEY=your-anthropic-key
```

Default models per provider (any per-stage variable overrides):

| Stage | Anthropic | OpenAI | Azure (deployment names) |
|---|---|---|---|
| Tier 2 relevance | `anthropic/claude-haiku-4-5-20251001` | `gpt-4o-mini` | `azure_ai/gpt-5.4` |
| Tier 3 extraction | `anthropic/claude-sonnet-4-6`, `anthropic/claude-opus-4-7` | `gpt-4o-mini`, `gpt-4o` | `azure_ai/grok-4.3` |
| Tier 3 adjudication / claim verification | `anthropic/claude-sonnet-4-6` | `gpt-4o` | `azure_ai/gpt-5.4` |
| Table router | `anthropic/claude-haiku-4-5-20251001` | `gpt-4o-mini` | `azure_ai/Kimi-K2.6-1` |
| Figure vision (recovery-layer figure reader; pedigree reader only with `EXTRACT_PEDIGREES`) | `anthropic/claude-sonnet-4-6` | `gpt-4o` | `azure_ai/gpt-5.4`; `azure_ai/gpt-5.3-codex-1` when `MODEL_PROVIDER=azure` is set |
| Extraction triage (`--extraction-triage-mode llm` or `hybrid` with a priority pass) | Tier 2 model | Tier 2 model | Tier 2 model |
| Count recovery (off by default) | `anthropic/claude-opus-4-8` | `gpt-4o` | `azure_ai/gpt-5.6-sol` |
| Full-coverage walk (`--full-coverage`) | `azure_ai/gpt-5.4` when Azure is configured, else the first Tier 3 model | same | `azure_ai/gpt-5.4` |
| Per-paper final check (parked, off) | `azure_ai/gpt-5.6-sol` | `azure_ai/gpt-5.6-sol` | `azure_ai/gpt-5.6-sol` |

The parked per-paper final check is an Azure-hosted independent reviewer for
every provider; enabled without Azure credentials it is reported as not run.
Azure names are deployments on the project's own AI Foundry resource: point
`AZURE_DEPLOYMENT_GPT54` (Tier 2, adjudication, the walk and, unless
`MODEL_PROVIDER=azure` is set, figure vision), `AZURE_DEPLOYMENT_KIMI`,
`AZURE_DEPLOYMENT_GROK`, `AZURE_DEPLOYMENT_GPT56_SOL` or the stage variables at
deployments on yours. A set `MODEL_PROVIDER=azure` keeps figure vision on
`gpt-5.3-codex-1`, the deployment earlier releases used; set `VISION_MODEL` to
a vision-capable deployment of yours. At Step 1, a stage that runs on a default
Azure deployment no `AZURE_DEPLOYMENT_*` variable names is listed as a run
warning.

To use deployments on multiple Azure resources, export `AZURE_AI_MODEL_ROUTES`
as a JSON object in the process environment. For example:

```bash
export AZURE_AI_MODEL_ROUTES='{"gpt-6-astra":{"api_base":"https://second-resource.services.ai.azure.com/openai/v1","api_key_env":"SECOND_AZURE_API_KEY"}}'
```

Supply `SECOND_AZURE_API_KEY` through your existing secret-management environment.
The route contains the variable's name, never its credential value. These
arbitrary key variables must be exported; Settings does not load them from
`.env`. Unlisted models use the ordinary `AZURE_AI_API_BASE` and
`AZURE_AI_API_KEY`. A selected route with a missing key or malformed endpoint
fails before dispatch. Both chat and Azure Responses vision paths honor the
per-deployment route. Selecting a deployment does not change stage defaults.

### Illustrative Cost Range

| Gene Size | Papers Extracted | Approx Cost |
|-----------|-----------------|-------------|
| Small (20 papers) | ~15 | $0.50-2.00 |
| Medium (100 papers) | ~60 | $2.00-8.00 |
| Large (300 papers) | ~150 | $5.00-20.00 |

*These are rough historical planning ranges, not current provider pricing.
Verify deployed-model prices and measure actual token usage before budgeting a
large run.*

---

## Required: NCBI Email

**Purpose:** Compliance with NCBI E-Utilities terms of service

This is just your email address, not an API key. NCBI uses it to contact you if your usage causes problems.

### Configuration

```bash
# Provided via command line (use your own address)
gvf extract KCNH2 --email you@example.org --output ./results
```

`gvf gvf-run --email` sets `NCBI_EMAIL` for the whole run. Set the `NCBI_*`
names: discovery, PMC harvesting and the recovery layers read only those.
`ENTREZ_EMAIL` is a fallback, read when `NCBI_EMAIL` is unset, only in paywall
recovery (`scripts/fetch_paywalled.py`, the paywall session, the Scholar PDF
fallback) and `scripts/fetch_reference_sequences.py`; `ENTREZ_API_KEY` is read
only by the Scholar PDF fallback.

---

## Recommended: NCBI API Key

**Purpose:** Increases rate limits from 3/sec to 10/sec

### How to Get It

1. Go to [ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/)
2. Click **Log in** → **Register** if needed
3. Go to your account settings
4. Find **API Key Management**
5. Click **Create an API Key**

### Configuration

```bash
# In your .env file
NCBI_API_KEY=your-ncbi-api-key
```

---

## Recommended: Elsevier API Key + Insttoken

**Purpose:** Access ScienceDirect content (Cell, Lancet, many journals)

### How to Get It

1. Go to [dev.elsevier.com](https://dev.elsevier.com/)
2. Click **Get Started** → Create an account
3. Verify your email
4. Create a new application:
   - Name: "GeneVariantFetcher Research"
   - Description: "Academic text mining for genetic variant extraction"
5. Copy the **API Key**

### Requirements

- Must be affiliated with an institution that has Elsevier access
- Use limited to non-commercial research
- Must comply with their [Text and Data Mining policy](https://www.elsevier.com/about/policies/text-and-data-mining)

### Insttoken

The API key alone does not unlock many subscribed ScienceDirect articles.
Institutional access can require an `X-ELS-Insttoken` header, configured as
`ELSEVIER_INSTTOKEN`. Current measured blockers live in
[RECALL_STATUS.md](RECALL_STATUS.md), not this credential guide.

Obtain it through your library's e-resources support or an approved
ScienceDirect TDM workflow. Treat it like a credential.

### Configuration

```bash
# In your .env file
ELSEVIER_API_KEY=your-elsevier-key
ELSEVIER_INSTTOKEN=your-x-els-insttoken
```

### Coverage

The API key and institutional token enable configured Elsevier routes when
article access is available. Measure newly recovered bodies and supplements
on the actual PMID set; a credential does not imply a fixed coverage gain.

---

## Recommended: Springer Nature API Key

**Purpose:** Access Springer and Nature content

### How to Get It

1. Go to [dev.springernature.com](https://dev.springernature.com/)
2. Click **Sign Up** → Create account
3. Verify your institutional email
4. Go to **Applications** → **Create Application**
5. Fill out the form:
   - Application Name: "GVF Research"
   - Use Case: "Text mining for genetic variant research"
6. Copy the **API Key**

### Requirements

- Institutional affiliation preferred
- Non-commercial research use
- Rate limits apply (generous for academic use)

### Configuration

```bash
# In your .env file
SPRINGER_API_KEY=your-springer-key
```

### Coverage

Access depends on the article and enabled API product. Check the download
ledger and missing-supplement worklist for the measured effect on your cohort.

---

## Optional: Wiley API Key

**Purpose:** Access Wiley Online Library content

### How to Get It

1. Go to [onlinelibrary.wiley.com/library-info/resources/text-and-datamining](https://onlinelibrary.wiley.com/library-info/resources/text-and-datamining)
2. Review their TDM (Text and Data Mining) policy
3. Click **Request Access** or contact tdm@wiley.com
4. Provide:
   - Your institutional affiliation
   - Research purpose
   - Expected usage volume
5. Wiley will provide API credentials

### Requirements

- Institutional subscription typically required
- TDM agreement must be signed
- Non-commercial research only

### Configuration

```bash
# In your .env file
WILEY_API_KEY=your-wiley-key
```

### Coverage

Access depends on the article and TDM entitlement. Measure usable bodies and
supplements separately; publisher presence alone does not prove count coverage.

---

## Optional: Library EZproxy (institutional access)

**Purpose:** route Cloudflare-fronted subscription publishers (Wiley, AHA,
Karger, Sage, NEJM) through your library's proxy, whose subscriber IP returns
licensed full text and supplements.

### Configuration

```bash
# In your .env file: your library's EZproxy login host (or the full prefix)
GVF_EZPROXY_HOST=login.proxy.library.your-institution.edu
# GVF_EZPROXY_PREFIX=https://login.proxy.library.your-institution.edu/login?url=
# Optional: a cookies.txt exported from Chrome, for headless runs or when GVF
# cannot read Chrome's cookie store
# GVF_COOKIE_FILE=/absolute/path/to/cookies.txt
```

Sign in through the proxy once in Chrome, then check the session:
`.venv/bin/python scripts/check_ezproxy.py` must exit 0.

### How gvf-run uses it

- **Not configured:** the run is an open-access run. It does not probe or
  stop, uses open-access copies and your publisher API keys, and lists the
  papers it could not acquire, with the reason, in
  `<run>/source_qc/not_acquired.csv`. `RUN_STATUS.json` records
  `summary.institutional_access.mode = "open_access"`.
- **Configured, session live:** paywalled recovery goes through the proxy
  (`mode = "institutional"`).
- **Configured, session missing or expired:** the run stops before extraction
  with exit code 5 and prints the refresh commands: sign in through the proxy
  in Chrome, or after a one-time `scripts/ezproxy_relogin.py --bootstrap` run
  `scripts/ezproxy_relogin.py` (both relogin commands need `GVF_COOKIE_FILE`),
  then `scripts/check_ezproxy.py`. `--allow-degraded-institutional` proceeds
  anyway and records the run as degraded (exit 3).

---

## Free: PubMed Central (PMC)

**No API key needed!**

PMC is a free full-text archive distinct from PubMed's citation database.
It includes participating-journal content, selected deposits and author
manuscripts; it does not contain every PubMed record or every open-access
article. See the [PMC FAQ](https://pmc.ncbi.nlm.nih.gov/about/faq/).

For automated retrieval, PMC provides article datasets through designated
services. Public readability is distinct from inclusion in the
[Open Access Subset](https://pmc.ncbi.nlm.nih.gov/tools/openftlist/).
Body availability also does not guarantee that the needed supplement is present.

---

## What Works Without Publisher Keys

GVF can discover candidate PMIDs, reuse cached sources, and try configured
public full-text routes. Extraction still requires an LLM provider. Missing
bodies or count-bearing supplements remain source gaps; neither discovery
completeness nor a fixed download percentage is guaranteed.

`--no-source-recovery` skips the later recovery pass. It does not restrict
ordinary harvesting to PMC. Start with the selected provider and NCBI email,
then use `<run>/source_qc/not_acquired.csv` (papers left abstract-only, with
the reason) and the source-QC worklist to decide which publisher access would
help. Keep provider-token usage and source availability as separate
measurements.

---

## Configuration Summary

Create a `.env` file in your GeneVariantFetcher directory:

```bash
# === REQUIRED (gvf-run --email sets it for the run) ===
NCBI_EMAIL=your-email@example.org

# === REQUIRED: one LLM provider (MODEL_PROVIDER only to choose among several) ===
ANTHROPIC_API_KEY=your-anthropic-key
# OPENAI_API_KEY=sk-your-openai-key
# AZURE_AI_API_KEY=your-azure-ai-key
# AZURE_AI_API_BASE=https://your-resource.services.ai.azure.com
# MODEL_PROVIDER=anthropic

# === LOCAL SOURCE CACHE (a machine with no external volume) ===
GVF_ALLOW_LOCAL_CORPUS=1

# === RECOMMENDED ===
NCBI_API_KEY=your-ncbi-key
ELSEVIER_API_KEY=your-elsevier-key
ELSEVIER_INSTTOKEN=your-elsevier-insttoken
SPRINGER_API_KEY=your-springer-key

# === OPTIONAL ===
WILEY_API_KEY=your-wiley-key
# Library proxy; leave unset for an open-access run
# GVF_EZPROXY_HOST=login.proxy.library.your-institution.edu

# Private review-gold pipeline (project-owner provisioned)
GVF_REVIEW_GOLD_TOKEN=your-machine-token
GVF_REVIEW_GOLD_URL=https://variantbrowser.org/review/api/gold-standard/
```

`GVF_REVIEW_GOLD_TOKEN` is not an LLM/provider key. It is the shared
machine-to-machine credential for reading lead-approved gold from the private
Variant_Browser Azure review database. The same value is stored as the Azure App
Service setting and the GVF GitHub Actions secret; rotate both together.

---

## Troubleshooting

### "Invalid API key" errors

1. Check for extra whitespace in your `.env` file
2. Verify the key hasn't expired
3. Ensure you're using the correct key type (API key, not secret key where applicable)

### "Rate limit exceeded"

1. Add NCBI_API_KEY for higher limits
2. GVF has built-in rate limiting; this usually indicates a configuration issue
3. Wait a few minutes and retry

### "Unauthorized" from publisher APIs

1. Verify your institution has a subscription
2. Check if you need to be on VPN/campus network
3. Some APIs require IP registration — contact the publisher

### Papers still missing

1. Check `source_qc/not_acquired.csv` (end of run) and
   `pmc_fulltext/paywalled_missing.csv` (harvest time) for blocked papers
2. Some papers require institutional access regardless of API keys
3. Very recent papers may not be available yet

---

## Measuring Cost and Coverage

Use the chosen run's source ledger and LLM traces. Report the number of attempted
papers, usable bodies, available count-bearing sections, model tokens and the
price basis/date. Credential combinations do not have a universal paper-coverage
percentage or dollar cost per gene. Dated observations remain in
[PROTOCOL_COST_EVAL.md](PROTOCOL_COST_EVAL.md); current validation and budget
constraints remain in [TASKS.md](../TASKS.md).

---

## Next Steps

- [QUICKSTART.md](QUICKSTART.md) — Get running with your keys
- [ARCHITECTURE.md](ARCHITECTURE.md) — Understand how GVF uses these APIs
- [OUTPUT_FORMAT.md](OUTPUT_FORMAT.md) — What GVF produces
