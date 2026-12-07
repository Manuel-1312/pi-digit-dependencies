Second audit of pi-digit-dependencies(1).zip (63 manifested files).
Historical documents recovered from the original 45-file ZIP; their SHA-256 values match the historical v2 manifests.

From this bundle's extracted root, with NumPy and SciPy installed:
  python audits/external/audit_pi_repository.py /path/to/original/pi-digit-dependencies.zip
  python audits/external/second_audit_pi.py /path/to/extracted/new/repo
  python audits/external/audit_exact_overlaps.py exact_overlaps.json
The latter generates an independent sieve (requires roughly 1.6 GB peak memory, estimate) and verifies all 70 cross-experiment validation set pairs.
These are audits of archived statistics and arithmetic indices, not a reconstruction of digits from the MIT file.
The first audit script targets the original archive, not the new archive format.
