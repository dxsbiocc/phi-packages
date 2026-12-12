---
name: credentials
description: "Zero-leakage credential setup, silent presence checks, and restricted third-party database license acknowledgment for Phi scientific workflows. Use whenever a tool, script, or MCP server requires an external service credential (e.g., NCBI, Semantic Scholar, Unpaywall, COSMIC, AlphaGenome) or a first-use academic license confirmation (KEGG, COSMIC, ClinPGx, STRING). Never ask users to paste secrets into chat or pass secrets on command lines."
license: MIT
metadata: {"version": "1.0.0", "category": "安全与合规", "license": "MIT"}
---

# Zero-Leakage Credentials & Third-Party License Protocol

Ensure external service credentials never enter chat transcripts, LLM context, shell command history, or process argument tables (`ps aux`), while handling restricted academic database terms cleanly and non-intrusively.

## 1. Non-Negotiable Invariants

1. **Never Read Secret Values**: Never run `cat`, `head`, `tail`, `less`, `printenv`, `env`, or `echo` on `~/.phi/.env`, `.env`, or any credential variable.
2. **Never Request Secrets in Chat**: Never ask the user to paste an access credential into the conversation.
3. **Never Pass Secrets via CLI Flags**: Scripts must load credentials internally from `~/.phi/.env` or process environment variables—never accept or pass raw secrets via command-line arguments.
4. **Least-Privilege Permissions**: Always store user credentials in `~/.phi/.env` with owner-only permissions (`chmod 600 ~/.phi/.env`).

## 2. Three-Step Credential Flow

### Step 1 — Silent Presence Check (Exit Code Only)

Check only whether the target variable is defined with a non-empty, non-whitespace value, inspecting exit status `0` (present) vs `1` (missing) without printing content:

```bash
grep -sqE '^(export[[:space:]]+)?<VAR_NAME>=[^[:space:]]' "${HOME}/.phi/.env" 2>/dev/null
```

If a project-local `.env` is also permitted by the workflow, check it with the same `-sqE` silent pattern.

### Step 2 — Hidden Local Terminal Entry (When Missing)

When Step 1 returns non-zero, **stop the dependent step** and provide the user a one-line hidden-input command to run directly in their own terminal:

- **macOS / Linux (bash & zsh compatible)**:
  ```bash
  printf 'Enter <VAR_NAME>: ' && IFS= read -rs _v && printf '\n' && [ -n "$_v" ] && (umask 077 && mkdir -p ~/.phi && printf '%s=%s\n' '<VAR_NAME>' "$_v" >> ~/.phi/.env && chmod 600 ~/.phi/.env); unset _v
  ```
- **Windows (PowerShell)**:
  ```powershell
  New-Item -ItemType Directory -Force -Path "$HOME\.phi" | Out-Null
  $s = Read-Host "Enter <VAR_NAME>" -AsSecureString
  $b = [Runtime.InteropServices.Marshal]::SecureStringToBSTR($s)
  try {
    $p = [Runtime.InteropServices.Marshal]::PtrToStringAuto($b)
    if ($p) { Add-Content -Path "$HOME\.phi\.env" -Value "<VAR_NAME>=$p" }
  } finally {
    [Runtime.InteropServices.Marshal]::ZeroFreeBSTR($b)
    Remove-Variable s, b, p -ErrorAction SilentlyContinue
  }
  ```

To rotate an existing key, instruct the user to delete or replace the previous `<VAR_NAME>=` line in `~/.phi/.env` rather than leaving duplicate keys.

Resume the workflow only after the user confirms they have saved the variable and Step 1 returns exit code `0`.

### Step 3 — In-Process Loading Inside Scripts

Inside Python or Node scripts, parse `~/.phi/.env` directly into `os.environ` / `process.env` only for missing keys, and redact any error messages before logging to `stderr`.

## 3. Restricted Third-Party Database First-Use Notice

For academic or non-commercial restricted databases (such as KEGG, COSMIC, ClinPGx, and STRING), check for a workspace acknowledgment marker before the first query:

- Marker path: `.phi/licenses/<source>.txt`
- **If absent**: Display the database name, its official license/terms URL, and a concise non-commercial/academic-use summary to the user once, then write an ISO-8601 acknowledgment timestamp to `.phi/licenses/<source>.txt` upon user confirmation.
- **If present**: Proceed silently without repeating the notice.

## 4. On-Demand Reference

For the standard list of biomedical environment variable names and restricted database license URLs, read [references/providers-and-licenses.md](references/providers-and-licenses.md).
