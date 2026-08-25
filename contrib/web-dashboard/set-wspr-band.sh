#!/usr/bin/env bash
#
# set-wspr-band.sh -- switch rtlsdr_wsprd to a different WSPR band
#
# Writes the dial frequency for the given band into a config file that a
# systemd unit reads via EnvironmentFile, then restarts that unit so the
# change takes effect. Intended to be called from cron for scheduled band
# rotation (see crontab.example), but works fine run by hand too.
#
# Usage:
#   set-wspr-band.sh <band> [conf-file] [systemd-unit]
#
# Examples:
#   set-wspr-band.sh 40m
#   set-wspr-band.sh 40m /etc/wspr-band.conf wsprd
#
# Requires root (or sudo) to write the conf file and restart the service,
# unless you've changed ownership/permissions to allow otherwise.

set -euo pipefail

BAND="${1:-}"
CONF_FILE="${2:-/etc/wspr-band.conf}"
UNIT="${3:-wsprd}"

if [[ -z "$BAND" ]]; then
    echo "Usage: $0 <band> [conf-file] [systemd-unit]" >&2
    echo "Known bands: 160m 80m 60m 40m 30m 20m 17m 15m 12m 10m" >&2
    exit 1
fi

# WSPR dial frequencies (MHz), USB dial. Keep in sync with the DIAL_FREQS
# table in contrib/web-dashboard/wspr_dashboard.py if you use both tools.
declare -A BAND_FREQ=(
    [160m]="1.8366M"
    [80m]="3.5686M"
    [60m]="5.2872M"
    [40m]="7.0386M"
    [30m]="10.1387M"
    [20m]="14.0956M"
    [17m]="18.1046M"
    [15m]="21.0946M"
    [12m]="24.9246M"
    [10m]="28.1246M"
)

FREQ="${BAND_FREQ[$BAND]:-}"
if [[ -z "$FREQ" ]]; then
    echo "Unknown band '$BAND'. Known bands: ${!BAND_FREQ[*]}" >&2
    exit 1
fi

echo "BAND_FREQ=${FREQ}" > "$CONF_FILE"
systemctl restart "$UNIT"
