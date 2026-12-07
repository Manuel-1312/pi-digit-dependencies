# Path mapping for the received audit evidence package

`SHA256SUMS.txt` and `README_AUDIT.txt` in this folder are kept
byte-identical to the files received in `pi_second_audit_evidence.zip`
(hash-verified before use — see `reports/AUDIT_ADDENDUM_V2.md` A-04). Their
paths are relative to that package's own root, which differs from where
the same files ended up in this repository:

| Path in the received package           | Path in this repository                    |
|-----------------------------------------|---------------------------------------------|
| `README_AUDIT.txt`                      | `audits/external/README_AUDIT.txt`           |
| `SHA256SUMS.txt`                        | `audits/external/SHA256SUMS.txt`             |
| `audits/external/*.py`, `*.log`, `*.json` | same path, unchanged                      |
| `historical_v2/preregistration/PREREGISTRATION_V2.md` | `preregistration/PREREGISTRATION_V2.md` |
| `historical_v2/reports/RESULTS_V2.md`   | `reports/RESULTS_V2.md`                      |

Only the **paths** differ because the two recovered historical documents
were used to restore the live frozen documents in their normal repository
locations, not kept as a separate copy. The **file contents and SHA-256
hashes are unchanged** -- `reports/AUDIT_ADDENDUM_V2.md` A-08 shows both
now match `manifests/MANIFEST_V2_PREREG.json` and
`manifests/MANIFEST_V2_FINAL.json` exactly, which in turn match the three
hashes in `SHA256SUMS.txt` above for those two files. Flagged by a third
round of external audit as a low-severity path inconsistency; noted here
rather than edited into the received files themselves.
