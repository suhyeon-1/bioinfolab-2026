import sys
 
STOPS = ["TAA", "TAG", "TGA"]
COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
 
def reverse_complement(seq):
    return "".join(COMPLEMENT.get(base, "N") for base in reversed(seq))
 
def find_orfs(seq, frame):
    orfs = []
    start = None
 
    for i in range(frame, len(seq) - 2, 3):
        codon = seq[i:i + 3]
 
        if codon == "ATG" and start is None:
            start = i
        elif codon in STOPS and start is not None:
            orfs.append((start, i + 3))
            start = None
 
    return orfs
 
seq = sys.argv[1].upper()
rc = reverse_complement(seq)
n = len(seq)
 
# 정방향(+) 가닥: 틀 +1, +2, +3
for frame in [0, 1, 2]:
    orfs = find_orfs(seq, frame)
    print("틀 +" + str(frame + 1), ":", orfs)
    for s, e in orfs:
        print("   ", seq[s:e], "길이", e - s)
 
# 역방향(-) 가닥: 역상보 서열에서 틀 -1, -2, -3
# 좌표는 원래(정방향) 서열 기준으로 변환해 함께 표시 (0-based, 끝 미포함)
for frame in [0, 1, 2]:
    orfs = find_orfs(rc, frame)
    fwd_coords = [(n - e, n - s) for s, e in orfs]
    print("틀 -" + str(frame + 1), ":", orfs, "→ 정방향 좌표", fwd_coords)
    for s, e in orfs:
        print("   ", rc[s:e], "길이", e - s)
