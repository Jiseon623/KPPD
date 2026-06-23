#python3 91_SD_scaffold_to_contig_level.py sample.agp sample_scaffold.bed > sample_contig.bed
# Only BED files that do not overlap gaps can be used.

import sys
from dataclasses import dataclass
from bisect import bisect_left
from typing import Dict, List, Tuple

@dataclass(frozen=True)
class AgpComponent:
    obj_beg: int      # 1-based inclusive
    obj_end: int      # 1-based inclusive
    comp_id: str
    comp_beg: int     # 1-based inclusive
    comp_end: int     # 1-based inclusive
    strand: str       # '+' or '-'

def parse_agp(agp_path: str) -> Dict[str, List[AgpComponent]]:
    """Read the AGP file and store per-scaffold contig information (excluding gaps)."""
    agp_map = {}
    with open(agp_path, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            cols = line.strip().split('\t')
            if cols[4] in ('N', 'U'):  # Skip gap types
                continue

            scaf_id = cols[0]
            comp = AgpComponent(
                obj_beg=int(cols[1]),
                obj_end=int(cols[2]),
                comp_id=cols[5],
                comp_beg=int(cols[6]),
                comp_end=int(cols[7]),
                strand=cols[8] if cols[8] not in ('na', '0') else '+'
            )
            agp_map.setdefault(scaf_id, []).append(comp)

    # Sort contigs within each scaffold by start coordinate for binary search
    for scaf in agp_map:
        agp_map[scaf].sort(key=lambda x: x.obj_beg)
    return agp_map

def lift_over(agp_map: Dict[str, List[AgpComponent]], bed_path: str):
    """Convert BED coordinates to contig coordinates and print them."""
    with open(bed_path, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            cols = line.strip().split('\t')
            scaf_id, b_start0, b_end0 = cols[0], int(cols[1]), int(cols[2])
            rest = cols[3:]

            if scaf_id not in agp_map:
                continue

            components = agp_map[scaf_id]
            # Binary search: find the contig that may contain the query start coordinate (1-based)
            q_start1 = b_start0 + 1
            idx = bisect_left([c.obj_end for c in components], q_start1)

            # Assuming no overlap with gaps, process the contigs covering this region
            while idx < len(components):
                comp = components[idx]
                if comp.obj_beg > b_end0: # Stop once we pass the BED end position
                    break

                # Compute the overlapping region (1-based inclusive)
                overlap_start = max(q_start1, comp.obj_beg)
                overlap_end = min(b_end0, comp.obj_end)

                if overlap_start <= overlap_end:
                    length = overlap_end - overlap_start + 1
                    offset = overlap_start - comp.obj_beg

                    if comp.strand == '+':
                        new_start1 = comp.comp_beg + offset
                        new_end1 = new_start1 + length - 1
                    else:
                        # Reverse-strand calculation: subtract offset from the contig end
                        new_end1 = comp.comp_end - offset
                        new_start1 = new_end1 - length + 1

                    # Output in 0-based BED format
                    res = [comp.comp_id, str(new_start1 - 1), str(new_end1)] + rest
                    sys.stdout.write("\t".join(res) + "\n")
                idx += 1

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(f"Usage: python {sys.argv[0]} <input.agp> <input.bed>")
        sys.exit(1)

    agp_data = parse_agp(sys.argv[1])
    lift_over(agp_data, sys.argv[2])
