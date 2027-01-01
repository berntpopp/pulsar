# Security Policy

## Supported Versions

Security fixes are provided for the latest minor release series:

| Version | Supported |
|---|---|
| `0.30.x` (latest) | Yes |
| `< 0.30.0` | No |

## Reporting a Vulnerability

**Do not open a public GitHub issue for security vulnerabilities.**

Report vulnerabilities privately through GitHub Security Advisories:

- <https://github.com/berntpopp/pulsar/security/advisories/new>

Please include:

- The pulsar version or git commit SHA (`pulsar --version --verbose`).
- A minimal input or command that reproduces the issue (for example, malformed FASTA/FASTQ/GTF/VCF/`.pidx` inputs causing out-of-bounds access, memory exhaustion, or path traversal).
- Your assessment of impact.

Maintainers aim to acknowledge private reports within 7 days and coordinate a fix and disclosure timeline with the reporter.

## Scope Note

pulsar is research software and is not certified for clinical diagnostic use. Do not attach identifiable patient data to vulnerability reports.
