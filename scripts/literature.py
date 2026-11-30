"""Write the public paper benchmark to stdout for storage on the compute system."""

import csv
import re
import sys
from urllib.request import urlopen

from bs4 import BeautifulSoup

BHAT = "https://arxiv.org/html/2608.30063v1"
CAVIERES = "https://arxiv.org/html/2601.19866v2#S4.T2.4"
DENG = "https://arxiv.org/abs/2604.21646"


def cell_value(cell):
    annotation = cell.find("annotation")
    value = annotation.get_text() if annotation else cell.get_text(strip=True)
    return value.replace(r"\,", "")


def central_value(cell):
    match = re.search(r"-?\d+(?:\.\d+)?", cell_value(cell))
    return float(match.group()) if match else ""


def distance_errors(cell):
    # Bhat's distance cells are TeX d^{+upper}_{-lower}.
    offsets = re.findall(r"[+-]\s*\d+(?:\.\d+)?", cell_value(cell).replace("$", ""))
    if len(offsets) != 2:
        raise ValueError(f"Expected asymmetric distance errors in {cell_value(cell)}")
    lower, upper = sorted(float(offset.replace(" ", "")) for offset in offsets)
    if not lower < 0 < upper:
        raise ValueError("Expected a negative and a positive distance offset")
    return -lower, upper


def bhat_rows():
    with urlopen(BHAT, timeout=60) as response:
        soup = BeautifulSoup(response.read(), "html.parser")
    table = next(
        table for table in soup.find_all("table")
        if table.find("tr") and "Gaia DR3 ID" in table.find("tr").get_text(" ", strip=True)
    )
    count = 0
    for row in table.find_all("tr"):
        cells = row.find_all("td")
        if len(cells) != 16 or not cells[0].get_text(strip=True).isdigit():
            continue
        index = int(cells[0].get_text(strip=True))
        source_id = int(cells[1].get_text(strip=True))
        category = cells[-1].get_text(strip=True)
        dist, rv, speed = map(central_value, (cells[5], cells[4], cells[10]))
        yield (f"Bhat-{index:02d}", source_id, "", category, dist, rv, speed, BHAT,
               *distance_errors(cells[5]))
        count += 1
    if count != 53:
        raise ValueError(f"Expected 53 rows in Bhat's public appendix, found {count}")


def main():
    rows = [
        # Table 2 repeats the SpecDis estimate. Table 4's MIST/SED branch is in hvs.orbits.
        ("DESI-312", 4226880901740499200, "", "bound_gc", 4.78, -172, "", CAVIERES, 0.83, 0.83),
        ("DESI-HVS1", 1323614710521141120, 39632956725136475, "hvs", 3.77, "", 523, DENG, 0.36, 0.39),
        ("M13-control", 1328057527774422144, "", "distance_conflict", "", -249, "", BHAT, "", ""),
        ("S5-HVS1", 6513109241989477504, "", "external_control", "", "", "",
         "https://arxiv.org/abs/1907.11725", "", ""),
    ]
    rows.extend(bhat_rows())
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("label", "source_id", "targetid", "category", "paper_distance_kpc",
                     "paper_rv_kms", "paper_speed_kms", "reference",
                     "paper_distance_minus_kpc", "paper_distance_plus_kpc"))
    writer.writerows(rows)


if __name__ == "__main__":
    main()
