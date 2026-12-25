"""
Prior-record check: what NASA's TESS-SPOC Data Validation (DV) reports on MAST already say about
the TIC 407152808 secondary eclipse, so that this repository does not claim it as unreported.
"""

import csv
import os
import xml.etree.ElementTree as ET

import requests

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs", "tic407152808_spoc_dv_secondary.csv")
URL = ("https://archive.stsci.edu/hlsps/tess-spoc/s{s:04d}/target/0000/0004/0715/2808/"
       "hlsp_tess-spoc_tess_phot_0000000407152808-s{s:04d}-s{s:04d}_tess_v1_dvr.xml")


def main():
    rows = []
    for s in (58, 78, 85, 86):
        r = requests.get(URL.format(s=s), timeout=60)
        r.raise_for_status()
        ns = {"dv": ET.fromstring(r.content).tag.split("}")[0].strip("{")}
        planet = ET.fromstring(r.content).find(".//dv:planetResults[@planetNumber='1']", ns)
        ws, d = planet.find(".//dv:weakSecondary", ns), planet.find(".//dv:weakSecondary/dv:depthPpm", ns)
        rows.append([s, r.headers.get("Last-Modified", ""), round(float(ws.attrib["maxMesPhaseInDays"]) / 3.8419607, 4),
                     round(float(ws.attrib["maxMes"]), 1), round(float(d.attrib["value"]) / 1e4, 3), round(float(d.attrib["uncertainty"]) / 1e4, 3)])
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sector", "file_last_modified", "phase", "max_mes", "depth_pct", "depth_error_pct"])
        w.writerows(rows)
    for q in rows:
        print(*q)


if __name__ == "__main__":
    main()
