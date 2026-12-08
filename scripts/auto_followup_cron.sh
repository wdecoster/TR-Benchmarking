#!/bin/bash -l
# Cron wrapper of scripts/auto_followup.py on the analysis server (login shell: cron's own environment has no Java/Nextflow/Apptainer in the PATH).
# Suggested crontab entry (Saturday 05:20 local time, after the GitHub release check of Saturday 02:17 UTC):
#   20 5 * * 6 $HOME/repositories/TR-Benchmarking/scripts/auto_followup_cron.sh
# Output of every invocation is appended to <results>/auto/cron.log; the per-tool status is in <results>/auto/<tool>-<version>/status.json.
D=${TRB_RESULTS:-$HOME/results/tr-benchmark}/auto
mkdir -p "$D"
{
  echo "=== $(date -Is)"
  cd "$HOME/repositories/TR-Benchmarking" && python3 scripts/auto_followup.py
  echo "exit $?"
} >> "$D/cron.log" 2>&1
