#!/usr/bin/env python3
"""
wspr_dashboard.py -- lightweight local web dashboard for rtlsdr-wsprd

Reads decode output from the rtlsdr_wsprd systemd journal (or a plain log
file) and serves a live-updating table + slippy map (Leaflet/OpenStreetMap)
of recent spots on your local network. No external services or accounts
required beyond what rtlsdr_wsprd itself already uses.

Usage:
    python3 wspr_dashboard.py --call KO4AQF --grid EL98pg

By default this reads from the "wsprd" systemd unit via `journalctl`. If
you're not running rtlsdr_wsprd under systemd, use --log-file instead to
tail a plain text log (e.g. `rtlsdr_wsprd ... >> /var/log/wspr.log 2>&1`).

Requires: Flask (`pip install flask` or `apt install python3-flask`)
"""

import argparse
import re
import subprocess
import threading
import time

from flask import Flask, render_template_string

app = Flask(__name__)
spots = []
lock = threading.Lock()
MAX_SPOTS = 300

SPOT_RE = re.compile(
    r'Spot\s*:\s*(?P<date>\d{4}-\d{2}-\d{2})\s+(?P<time>\d{2}:\d{2})z\s+'
    r'(?P<snr>-?\d+\.\d+)\s+(?P<dt>-?\d+\.\d+)\s+(?P<freq>\d+\.\d+)\s+'
    r'(?P<drift>-?\d+)\s+(?P<call>\S+)\s+(?P<loc>\S+)\s+(?P<pwr>\d+)'
)

# Dial frequencies (MHz) used to bucket an observed frequency into a band
DIAL_FREQS = {
    "160m": 1.8366, "80m": 3.5686, "60m": 5.2872, "40m": 7.0386,
    "30m": 10.1387, "20m": 14.0956, "17m": 18.1046, "15m": 21.0946,
    "12m": 24.9246, "10m": 28.1246, "6m": 50.2930, "4m": 70.0286,
    "2m": 144.4890,
}

# Approximate PSK Reporter-style band colors
BAND_COLORS = {
    "160m": "#A6FF00", "80m": "#FF69B4", "60m": "#0000CD", "40m": "#1E90FF",
    "30m": "#2ECC71", "20m": "#FFA500", "17m": "#FFD700", "15m": "#8B4513",
    "12m": "#FF3B3B", "10m": "#9400D3", "6m": "#00CED1", "4m": "#DC143C",
    "2m": "#7FFFD4", "other": "#AAAAAA",
}


def freq_to_band(freq_mhz):
    try:
        f = float(freq_mhz)
    except (TypeError, ValueError):
        return "other"
    best_band, best_dial = min(DIAL_FREQS.items(), key=lambda kv: abs(kv[1] - f))
    return best_band if abs(best_dial - f) < 0.05 else "other"


def grid_to_latlon(grid):
    """Convert a 4 or 6-character Maidenhead grid locator to (lat, lon)."""
    if not grid or len(grid) < 4:
        return None
    g = grid.strip()
    try:
        a = ord('A')
        lon = (ord(g[0].upper()) - a) * 20 - 180
        lat = (ord(g[1].upper()) - a) * 10 - 90
        lon += int(g[2]) * 2
        lat += int(g[3]) * 1
        if len(g) >= 6 and g[4].isalpha() and g[5].isalpha():
            lon += (ord(g[4].lower()) - ord('a')) * (5 / 60)
            lat += (ord(g[5].lower()) - ord('a')) * (2.5 / 60)
            lon += (5 / 60) / 2
            lat += (2.5 / 60) / 2
        else:
            lon += 1
            lat += 0.5
        return round(lat, 5), round(lon, 5)
    except (ValueError, IndexError):
        return None


def backfill_from_journal(unit):
    hist = subprocess.run(
        ["journalctl", "-u", unit, "-n", "2000", "--no-pager"],
        capture_output=True, text=True
    )
    with lock:
        for line in hist.stdout.splitlines():
            m = SPOT_RE.search(line)
            if m:
                spots.insert(0, m.groupdict())
        del spots[MAX_SPOTS:]


def tail_journal(unit):
    backfill_from_journal(unit)
    proc = subprocess.Popen(
        ["journalctl", "-u", unit, "-f", "-n", "0", "--no-pager"],
        stdout=subprocess.PIPE, text=True
    )
    for line in proc.stdout:
        m = SPOT_RE.search(line)
        if m:
            with lock:
                spots.insert(0, m.groupdict())
                del spots[MAX_SPOTS:]


def tail_log_file(path):
    with open(path, "r") as f:
        f.seek(0, 2)  # start at end of file
        while True:
            line = f.readline()
            if not line:
                time.sleep(1)
                continue
            m = SPOT_RE.search(line)
            if m:
                with lock:
                    spots.insert(0, m.groupdict())
                    del spots[MAX_SPOTS:]


def service_active(unit):
    r = subprocess.run(["systemctl", "is-active", unit], capture_output=True, text=True)
    return r.stdout.strip()


TEMPLATE = """
<!doctype html><html><head><title>WSPR Receiver{{ ' - ' + home_call if home_call else '' }}</title>
<meta http-equiv="refresh" content="60">
<link rel="stylesheet" href="https://unpkg.com/leaflet@1.9.4/dist/leaflet.css" />
<script src="https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"></script>
<style>
body{font-family:sans-serif;margin:2em;background:#111;color:#eee}
h1{color:#7fd} table{border-collapse:collapse;width:100%;margin-top:1em}
th,td{padding:6px 10px;border-bottom:1px solid #333;text-align:left}
th{color:#7fd} .status-active{color:#4f4} .status-inactive{color:#f44}
.badge{background:#222;padding:2px 8px;border-radius:4px;margin-right:8px}
#map{height:480px;border-radius:6px;margin-top:1em}
#legend{margin-top:0.75em;display:flex;flex-wrap:wrap;gap:10px;font-size:0.85em}
.legend-item{display:flex;align-items:center;gap:5px}
.legend-swatch{width:12px;height:12px;border-radius:50%;display:inline-block}
.leaflet-tooltip{background:#222;color:#eee;border:1px solid #555}
</style></head><body>
<h1>WSPR Receiver Dashboard</h1>
<p>
{% if home_call %}<span class="badge">Callsign: {{ home_call }}</span>{% endif %}
<span class="badge">Service: <span class="status-{{ 'active' if active=='active' else 'inactive' }}">{{ active }}</span></span>
<span class="badge">Spots shown: {{ spots|length }}</span>
</p>

<div id="map"></div>
<div id="legend">
{% for band, color in band_colors.items() %}
<span class="legend-item"><span class="legend-swatch" style="background:{{ color }}"></span>{{ band }}</span>
{% endfor %}
</div>

<table>
<tr><th>Time (UTC)</th><th>Call</th><th>Grid</th><th>Band</th><th>SNR</th><th>Freq (MHz)</th><th>Drift</th><th>Power (dBm)</th></tr>
{% for s in spots %}
<tr><td>{{ s.date }} {{ s.time }}z</td><td>{{ s.call }}</td><td>{{ s.loc }}</td><td>{{ s.band }}</td>
<td>{{ s.snr }}</td><td>{{ s.freq }}</td><td>{{ s.drift }}</td><td>{{ s.pwr }}</td></tr>
{% endfor %}
</table>

<script>
const homeLatLon = {{ home_latlon | tojson }};
const spotData = {{ spot_geo | tojson }};

const map = L.map('map', {worldCopyJump:true}).setView(homeLatLon || [20, 0], homeLatLon ? 4 : 2);
L.tileLayer('https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png', {
    attribution: '&copy; OpenStreetMap contributors',
    maxZoom: 12
}).addTo(map);

if (homeLatLon) {
    L.circleMarker(homeLatLon, {radius:8, color:'#7fd', fillColor:'#7fd', fillOpacity:1})
        .addTo(map)
        .bindTooltip('{{ home_call or "Home" }}', {direction:'top', sticky:true});
}

spotData.forEach(s => {
    if (!s.lat) return;
    const marker = L.circleMarker([s.lat, s.lon], {
        radius:6, color:s.color, fillColor:s.color, fillOpacity:1, weight:1
    }).addTo(map);
    marker.bindTooltip(
        s.call + ' (' + s.loc + ')<br>' + s.band + ' &middot; ' + s.date + ' ' + s.time + 'z<br>SNR ' + s.snr + ' dB',
        {direction:'top', sticky:true}
    );
    if (homeLatLon) {
        L.polyline([homeLatLon, [s.lat, s.lon]], {color:s.color, weight:1, opacity:0.35}).addTo(map);
    }
});
</script>

</body></html>
"""


def make_app(args):
    home_latlon = grid_to_latlon(args.grid) if args.grid else None

    @app.route("/")
    def index():
        with lock:
            spot_list = list(spots)

        spot_geo = []
        display_spots = []
        for s in spot_list:
            band = freq_to_band(s["freq"])
            display_spots.append({**s, "band": band})
            ll = grid_to_latlon(s["loc"])
            entry = {**s, "band": band, "color": BAND_COLORS.get(band, BAND_COLORS["other"])}
            if ll:
                entry["lat"], entry["lon"] = ll
            spot_geo.append(entry)

        resp = app.make_response(render_template_string(
            TEMPLATE,
            spots=display_spots,
            active=service_active(args.unit) if not args.log_file else "n/a",
            home_call=args.call,
            home_latlon=list(home_latlon) if home_latlon else None,
            spot_geo=spot_geo,
            band_colors=BAND_COLORS,
        ))
        resp.headers["Cache-Control"] = "no-store"
        return resp

    return app


def main():
    parser = argparse.ArgumentParser(description="Local web dashboard for rtlsdr-wsprd")
    parser.add_argument("--call", default=None, help="Your callsign (shown on the map/header)")
    parser.add_argument("--grid", default=None, help="Your Maidenhead grid locator (for the home marker)")
    parser.add_argument("--unit", default="wsprd", help="systemd unit name running rtlsdr_wsprd (default: wsprd)")
    parser.add_argument("--log-file", default=None, help="Tail a plain log file instead of the systemd journal")
    parser.add_argument("--host", default="0.0.0.0", help="Bind address (default: 0.0.0.0)")
    parser.add_argument("--port", type=int, default=8080, help="Bind port (default: 8080)")
    args = parser.parse_args()

    if args.log_file:
        threading.Thread(target=tail_log_file, args=(args.log_file,), daemon=True).start()
    else:
        threading.Thread(target=tail_journal, args=(args.unit,), daemon=True).start()

    flask_app = make_app(args)
    flask_app.run(host=args.host, port=args.port)


if __name__ == "__main__":
    main()
