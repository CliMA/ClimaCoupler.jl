#!/bin/bash
# Plot the WeatherBench scores of recent nightly builds (weatherbench_history.pdf).
#
# Lists the last N_BUILDS builds of the nightly pipeline on main with the Buildkite REST API,
# keeps the scheduled ones (source "schedule"), downloads the wxscores_*.csv artifacts of their
# WeatherBench report job, adds the CSV of this build and calls plot_history.jl. The uploaded
# CSVs are the history; nothing is kept on disk between builds. Needs BUILDKITE_API_TOKEN (read
# access to builds and artifacts), curl and jq. Without a token or earlier results it prints a
# message and exits 0.
#
# Usage (from the ClimaCoupler root): history.sh [output_dir]   (default output/weatherbench_history)
# The plot step uses the Julia project in JULIA_PROJECT (default experiments/AMIP).
set -euo pipefail

ORG="clima"
PIPELINE="climacoupler-coarse-nightly-amip"
REPORT_STEP="weatherbench_report" # step key in .buildkite/nightly/pipeline.yml
N_BUILDS=40                       # builds to look at (about 8 weeks of 5 nightly builds)

out=${1:-output/weatherbench_history}
csv_dir="$out/csv"
mkdir -p "$csv_dir"

if [[ -n "${BUILDKITE_API_TOKEN:-}" ]]; then
    echo "--- Download the scores of recent scheduled main builds"
    api="https://api.buildkite.com/v2/organizations/$ORG/pipelines/$PIPELINE"
    get() { curl -sfL -H "Authorization: Bearer $BUILDKITE_API_TOKEN" "$@"; }
    jobs=$(get "$api/builds?branch=main&per_page=$N_BUILDS" | jq -r --arg step "$REPORT_STEP" \
        '.[] | select(.source == "schedule") | .number as $n | .jobs[] | select(.step_key == $step) | "\($n) \(.id)"') ||
        echo "Could not list the builds of $PIPELINE"
    while read -r number job; do
        [[ -n "$number" ]] || continue
        artifacts=$(get "$api/builds/$number/jobs/$job/artifacts" |
            jq -r '.[] | select(.filename | startswith("wxscores_")) | "\(.filename) \(.download_url)"') || true
        [[ -n "$artifacts" ]] || { echo "build $number: no scores"; continue; }
        while read -r name url; do
            get "$url" -o "$csv_dir/$name" && echo "build $number: $name" || echo "build $number: download of $name failed"
        done <<<"$artifacts"
    done <<<"${jobs:-}"
else
    echo "No BUILDKITE_API_TOKEN: no scores of earlier builds"
fi

# this build (a manual build is not in the list above)
cp output/weatherbench_*/artifacts/wxscores_*.csv "$csv_dir/" 2>/dev/null || true

n=$(find "$csv_dir" -name 'wxscores_*.csv' | wc -l)
if ((n < 2)); then
    echo "Scores of $n build(s) only: skipping the WeatherBench history plot"
    exit 0
fi
echo "--- Plot the scores of $n builds"
julia --color=yes --project="${JULIA_PROJECT:-experiments/AMIP}" experiments/weatherbench/plot_history.jl \
    "$csv_dir" "$out/artifacts/weatherbench_history.pdf"
