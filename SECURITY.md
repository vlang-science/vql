# Security Policy

## Supported Versions

Security fixes are prepared for the latest release and the `main` branch of `vlang-science/vql`.
Users should upgrade to the latest release to receive fixes. Older releases may not receive
security updates.

## Scope & Ecosystem Isolation

`vql` is a quantum simulation, quantum information science (QIS), and quantum error correction
(QEC) library. It is **not** a cryptographic provider. Production post-quantum cryptography
belongs exclusively in `vlang-science/vpqc` and V's standard library (`crypto.*`, `x.crypto.*`).

## Reporting a Vulnerability

Please report suspected vulnerabilities (including memory-exhaustion / integer-overflow bugs in
simulation admission controls or parser vulnerabilities in OpenQASM import) through GitHub's
private vulnerability reporting feature on the
[VQL Security page](https://github.com/vlang-science/vql/security) or privately to the
`vlang-science` maintainers. Do not report security issues in public issues, discussions, or pull
requests.

Include the affected version or commit, reproduction steps, potential impact, and any known
mitigations. Avoid including secrets or personal data in the report.

Maintainers acknowledge private reports within 72 hours, coordinate a fix and regression test
on a private fork, and disclose after a patched release is available.
