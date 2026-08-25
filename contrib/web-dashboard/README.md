# WSPR Dashboard (optional companion tool)

A small, self-contained local web dashboard that reads directly from the systemd
journal. It assumes you are running wsprd as a service. 

## What it looks like

A table of recent spots (time, call, grid, band, SNR, frequency, drift,
power) plus a map showing your station and everywhere you've heard, with
each band in its own color and hover tooltips on every marker.

## Requirements

- Python 3
- Flask (`pip install flask` or `sudo apt install python3-flask`)
- `rtlsdr_wsprd` running under systemd (recommended) or logging to a file

## Quick start

If you're running `rtlsdr_wsprd` as a systemd service (see the main
[README](../../README.md) for a sample unit file), just point the dashboard
at that unit name:

```bash
python3 wspr_dashboard.py --call YOURCALL --grid AB12cd --unit wsprd
```

Then open `http://<host>:8080` from any device on your local network.

If you're not using systemd, redirect `rtlsdr_wsprd`'s output to a log file
and tail that instead:

```bash
rtlsdr_wsprd -f 20m -c YOURCALL -l AB12cd -g 0 >> /var/log/wspr.log 2>&1 &
python3 wspr_dashboard.py --call YOURCALL --grid AB12cd --log-file /var/log/wspr.log
```

### Options

| Flag         | Default   | Description                                          |
|--------------|-----------|-------------------------------------------------------|
| `--call`     | *(none)*  | Your callsign, shown in the header and home tooltip   |
| `--grid`     | *(none)*  | Your grid locator, used to place the home marker      |
| `--unit`     | `wsprd`   | systemd unit name to read from via `journalctl`       |
| `--log-file` | *(none)*  | Tail a plain log file instead of the systemd journal  |
| `--host`     | `0.0.0.0` | Bind address                                          |
| `--port`     | `8080`    | Bind port                                             |

## Running it persistently

A sample systemd unit is included in [`wspr-dashboard.service.example`](wspr-dashboard.service.example).
Copy it to `/etc/systemd/system/wspr-dashboard.service`, edit the `--call`/
`--grid`/`--unit` values, then:

```bash
sudo systemctl daemon-reload
sudo systemctl enable --now wspr-dashboard
```

## How it works

`rtlsdr_wsprd` prints one line per decode cycle, e.g.:

```
Spot :  2026-08-24 18:42z -11.92  -0.23  14.097124  0   N1QWI   FN42 40
```

The dashboard parses these lines (via `journalctl -f` or a file tail),
converts each spot's grid locator to latitude/longitude with the standard
Maidenhead algorithm, buckets the observed frequency into a band, and
renders everything with Flask + Leaflet. Nothing is persisted to disk;
history is whatever is available in the last ~2000 journal lines (or
however far back your log file goes) at the time the dashboard starts.

