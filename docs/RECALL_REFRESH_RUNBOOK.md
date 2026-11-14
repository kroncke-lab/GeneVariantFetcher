# Idempotent Recall-Refresh Runbook

How to re-run the recall pipeline over time — when **more papers are published**
or **API permissions expand** (a new Springer/Wiley key, off-VPN access) — and
have it pick up *only the new work*. Every step here is idempotent: re-running
on an unchanged corpus is a no-op.

History/benchmarks: [`RECALL_HISTORY.md`](RECALL_HISTORY.md). Current numbers:
[`RECALL_STATUS.md`](RECALL_STATUS.md). Historical supplement recovery summary:
[`SUPPLEMENT_ACQUISITION_PLAN.md`](SUPPLEMENT_ACQUISITION_PLAN.md). Cold-start a
brand-new gene: [`NEW_GENE_RUNBOOK.md`](NEW_GENE_RUNBOOK.md).

Scope: use this for an existing run or scored gene when new source access,
papers, or recovery logic might improve recall. Use `QUICKSTART.md` for setup
and `END_TO_END_RECALL_RUN.md` only when recreating the workflow on another
machine.

## One command (the common case)

```bash
# measure what new supplements/papers would add (no canonical mutation):
python scripts/refresh_recall.py --gene SCN5A --run-dir <run-dir-with-extractions-and-SCN5A.db>
# measure AND promote into the canonical DB if it improves (backs up first):
python scripts/refresh_recall.py --gene SCN5A --run-dir <run-dir> --land
# use a non-default consolidated corpus:
python scripts/refresh_recall.py --gene SCN5A --run-dir <run-dir> --corpus <corpus>
```

`refresh_recall.py` composes the idempotent pieces: fetch publisher supplements →
bridge the corpus to a flat harvest dir → `refresh_run_db` (fold on-disk
supplements + acceptance-gated re-extract of any paper whose folded source now
yields more variants) → score vs gold → optionally surgically land into the
canonical DB (preserving ClinVar/PubTator/figure layer rows, reverting on any
regression). If nothing new is found, it reports a no-op and exits.

## The two growth scenarios

### A. New papers were published
1. Re-run discovery + harvest for the gene (adds new papers; reuses cached source
   for old ones — `gvf-run` is corpus-as-cache):
   ```bash
   gvf gvf-run <GENE> --email you@example.com --output results/
   ```
   New full text/supplements/figures fold into `corpus/<GENE>/<PMID>/` via the
   `--corpus-sync` step (default on); already-cached usable papers are skipped.
2. `python scripts/refresh_recall.py --gene <GENE> --run-dir <run> --land`
   re-extracts only the new/changed papers and lands the gains.

### B. A new/upgraded API key or access (e.g. Springer key, Wiley off-VPN)
1. Add the key to `.env` (see [`API_KEYS.md`](API_KEYS.md)).
2. Reconcile supplements — previously-blocked files are now reachable, while
   already-fetched files are retained:
   ```bash
   python scripts/fetch_elsevier_supplements.py --gene <GENE> --corpus <corpus>
   # Springer/Wiley support requires a verified downloader before use.
   ```
3. `python scripts/refresh_recall.py --gene <GENE> --run-dir <run> --land`.

## Why each step is idempotent (safe to re-run)

| Step | Tool | Idempotency guarantee |
|---|---|---|
| Source acquisition | `gvf gvf-run` (corpus-as-cache) | Reuses usable cached source per PMID; a `stub` falls through to a fresh fetch so a new key re-attempts it. |
| Corpus build | `scripts/build_source_corpus.py --apply` | Never-downgrade: adds new papers, upgrades only compromised categories; a clean re-run is a no-op. |
| Supplement fetch | `scripts/fetch_elsevier_supplements.py` | Reconciles each publisher `mmc` reference independently, reuses matching sibling-gene files, downloads only missing files, and caches a verified-complete reference manifest so later runs skip the article XML request; converges to 0-new. |
| Supplement fold | `harvesting/supplement_fold.py` (wired into fetch, corpus reuse, and refresh) | Sentinel-delimited, migrates legacy inline blocks, writes a backup only on change, and returns a byte-stable no-op on rerun. |
| Re-extraction | `scripts/refresh_run_db.py` | Selects a paper only for a recorded reason: a missing or abstract-only extraction, a changed or unbound source fingerprint, a forced PMID, or a deterministic variant-count or paired-notation lift. A paper with none of these is not re-selected. Regression + explosion acceptance gates. |
| Land into canonical | `scripts/refresh_recall.py --land` | Backs up the canonical DB first; deletes only extraction-origin rows (preserves layer rows); reverts if the landed DB scores below canonical. |

## Manual building blocks (if you want the steps individually)

```bash
# 1. fetch supplements the full-text API dropped (idempotent)
python scripts/fetch_elsevier_supplements.py --gene SCN5A --corpus corpus
# 2. QC: how many on-disk supplements aren't yet folded into FULL_CONTEXT
python scripts/recall_audit/supplement_fold_gap.py --genes SCN5A
# 2a. fold a nested corpus directly (no network)
python scripts/fold_supplements.py --corpus corpus --genes SCN5A
# 3. bridge nested corpus -> flat harvest dir
python scripts/corpus_to_harvest.py --gene SCN5A --out /tmp/harvest/SCN5A
# 4. refresh (folds supplements + acceptance-gated re-extract); writes a NEW db
python scripts/refresh_run_db.py --gene SCN5A --run-dir <run> \
    --harvest-dir /tmp/harvest/SCN5A --stage-extractions \
    --output-db /tmp/SCN5A.refreshed.db --skip-recovery
# 5. score
python scripts/run_recall_suite.py --score --genes SCN5A \
    --db SCN5A=/tmp/SCN5A.refreshed.db --outdir /tmp/score
```

For turnkey source recovery, `source_acquisition_audit.py` writes a separate
`supplement_input.csv`. `gvf-run` sends that queue to
`fetch_elsevier_supplements.py --input ... --source-override-out ...` and sends
only genuinely missing/stub article bodies to `fetch_paywalled.py`. This avoids
re-downloading a usable full text merely because its supplement is incomplete.

## Getting past the Cloudflare wall (Wiley / Karger / Sage) — automated

Wiley Online Library (and Karger/Sage) sit behind a Cloudflare **managed
challenge** — plain `requests` and headless browsers get HTTP 403 "Just a
moment…". The robust, authorized, *automated* way past it for a **licensed
institution** is to route the request through the **library EZproxy**: its egress
IP is allowlisted by the publisher as a paying subscriber, so the proxied request
returns licensed full text + `/action/downloadSupplement` files with no CF
challenge. (You are accessing content the institution is licensed for — this is
authorized subscriber access, not circumvention of payment.)

### Setup (one-time)
1. Log into the library EZproxy once in Chrome (Vanderbilt SSO). **VUMC users
   must sign in with their `…@vumc.org` email** (not a VUnet/VUMC ID), or the
   proxy returns an access-denied page even after authenticating. This drops an
   EZproxy session cookie on `.proxy.library.vanderbilt.edu` that
   `cookie_loader.py` already reads (`proxy.library.vanderbilt.edu` query catches
   the apex-domain cookie); it typically lasts the SSO session (days–weeks).
2. Point GVF at the proxy in `.env` (pick the form your library uses). Use the
   **`login.` subdomain** — the live proxy uses EZproxy host-rewriting with a
   wildcard cert (`*.proxy.library.vanderbilt.edu`) that does NOT cover the bare
   apex, so `https://proxy.library.vanderbilt.edu/...` throws a cert/privacy error:
   ```bash
   GVF_EZPROXY_PREFIX="https://login.proxy.library.vanderbilt.edu/login?url="
   # or just:  GVF_EZPROXY_HOST="login.proxy.library.vanderbilt.edu"
   # GVF_EZPROXY_ALL=1   # optional: proxy ALL publisher URLs, not just the CF-blocked set
   ```
3. Verify it clears Cloudflare:
   ```bash
   python scripts/check_ezproxy.py --doi 10.1111/jce.14865
   ```
   PASS = a 200 with no CF challenge and a real body. (Verified live 2026-06-08:
   the `login.` host returns the full ~290 KB licensed Wiley article; the bare
   apex throws a cert error.)

### Session refresh (when the preflight reports an expired session)

The EZproxy *session* cookie dies server-side long before the VUMC Microsoft
SSO session does, so the refresh is automatable. One-time bootstrap (a visible
browser opens; complete the Microsoft MFA with your `@vumc.org` identity):

```bash
.venv/bin/python scripts/ezproxy_relogin.py --bootstrap
```

Every later refresh is headless and unattended — it re-mints the session
cookie through the saved SSO session, merges it into `GVF_COOKIE_FILE`, and
verifies with the same live probe `gvf-run` uses:

```bash
.venv/bin/python scripts/ezproxy_relogin.py
```

`gvf-run`'s institutional preflight also attempts this refresh by itself when
it detects an expired session and the bootstrapped profile exists
(`GVF_EZPROXY_AUTOHEAL=0` disables). The profile
(`.gvf/ezproxy_profile` in the repo, override `GVF_EZPROXY_PROFILE_DIR`) holds live SSO
tokens: it is created `chmod 700` and must never be committed or copied off
the machine. Exit codes: `0` refreshed+verified, `3` the SSO session itself
expired (re-run with `--bootstrap`), `4` cookie refreshed but the probe still
blocked.

### Automated from then on
With the cookie present and `GVF_EZPROXY_*` set, every CF-blocked publisher
request is rewritten through the proxy automatically — `make_session()` installs
the rewriter (`harvesting/browser_html/ezproxy.install_on_session`), the Wiley
browser strategy proxies its navigation, and supplement downloads route the same
way. No per-run human step until the SSO session expires (re-do step 1).

### Fallbacks (when EZproxy isn't available)
- **Persistent authenticated browser profile** — solve CF + log in once in a
  visible browser, reuse the profile unattended afterward:
  ```bash
  python scripts/fetch_paywalled.py --input <queue.csv> --output <dir> \
      --no-headless --browser-profile-dir .gvf/wiley_profile \
      --auth-url "https://onlinelibrary.wiley.com/"
  ```
  The warmed profile re-passes the managed challenge silently on later headless
  runs while the `cf_clearance` cookie is valid (~30 min–hours, IP+UA bound).
- **Stealth/undetected browser (optional dep)** — for fully unattended CF passing
  without a proxy, swap the Playwright backend for a patched one (`patchright`)
  or `nodriver`; works best from a clean/residential/institutional IP. Not added
  by default (heavyweight dep + arms-race); EZproxy is preferred.

Karger (0.3%) and Sage (0.0%) carry almost none of the recall gap, so the payoff
here is overwhelmingly **Wiley**.

## Notes
- The canonical DBs live under `results/` and the consolidated local
  `validation_runs/canonical_baseline/` directory. They are **gitignored
  (local)**; the refresh updates them in place (with backups). Commit only the
  code + docs, never the DBs.
- Do **not** wholesale-rebuild a canonical DB with bare `migrate(extractions)` —
  it drops the ClinVar/PubTator/figure layer rows the canonical DB accumulated.
  Use `refresh_recall.py --land` (surgical, layer-preserving) instead.
- After landing, append the new benchmark to [`RECALL_HISTORY.md`](RECALL_HISTORY.md)
  and update the current numbers in [`RECALL_STATUS.md`](RECALL_STATUS.md).
