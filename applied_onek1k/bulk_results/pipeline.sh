#!/usr/bin/env bash

trait="$1"
log="logs/${trait}.log"

mkdir -p logs

{
  echo "========================================"
  echo "Pipeline started for trait: ${trait}"
  echo "Run date: $(date '+%Y-%m-%d %H:%M:%S %Z')"
  echo "========================================"

  echo "[START] run_TWAS.sh"
  bash run_TWAS.sh "${trait}"

  echo "[START] agg_TWAS.sh"
  bash agg_TWAS.sh "${trait}"

  echo "[START] run_TCSC.sh"
  bash run_TCSC.sh "${trait}"

  echo "========================================"
  echo "Pipeline finished for trait: ${trait}"
  echo "End date: $(date '+%Y-%m-%d %H:%M:%S %Z')"
  echo "========================================"
  echo
} >>"$log" 2>&1