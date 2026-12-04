# Security Policy

## Supported Versions

heavy-fermions is in early development (v0.1.x). Only the latest commit on the `main`
branch receives security attention.

| Version       | Supported |
|---------------|-----------|
| 0.1.x (HEAD)  | yes       |
| earlier       | no        |

## Scope

heavy-fermions is a local numerical reference: a Python oracle, two compiled
command-line implementations and their tests. It runs no network service and
reads only the files of this repository (the golden vectors) and its command-line
arguments.

## Reporting a Vulnerability

If you find an issue that would affect a user running heavy-fermions, for example
a malformed golden-vector file that makes a backend read out of bounds, please report
it privately before opening a public issue.

**Contact:** private vulnerability reporting on GitHub: the Security tab of this repository, *Report a vulnerability* (https://github.com/lege-artis/heavy-fermions/security/advisories/new).  
**Title:** `[heavy-fermions SECURITY] <brief description>`

Expected response time: within 7 days. If the issue is confirmed, a fix or
mitigation note will be published in the next commit and credited to the reporter
(unless anonymity is requested).

Do not open a public GitHub issue for security-sensitive findings until a fix
or documented mitigation is in place.
