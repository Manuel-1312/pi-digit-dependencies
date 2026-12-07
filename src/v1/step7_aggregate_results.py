"""
Audit response (third round): results_FINAL_ALL.json had no explicit
generator in the reproduction sequence. It is exactly the merge of the
three per-run v1.0 result files already produced by step1/step2
(results_pi.json), step3 (results_controls_part1.json, part1 of the
synthetic controls) and step4 (results_controls_part2.json, the
remaining controls) -- verified byte-for-byte equal to the archived
results/v1/results_FINAL_ALL.json before adding this script.
"""
import json

merged = {}
merged['pi'] = json.load(open('results_pi.json'))
merged.update(json.load(open('results_controls_part1.json')))
merged.update(json.load(open('results_controls_part2.json')))

with open('results_FINAL_ALL.json', 'w') as f:
    json.dump(merged, f, indent=2)

print("saved results_FINAL_ALL.json (merge of results_pi.json + "
      "results_controls_part1.json + results_controls_part2.json)")
print("V1_STEP7_AGGREGATE OK")
