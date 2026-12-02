import sys
from parse_gff import read_gff

features = read_gff(sys.argv[1])

# 1. type이 CDS인 주석만 골라낸다
cds_list = [f for f in features if f["type"] == "CDS"]

# 2. 각 CDS의 길이 = end - start + 1 (GFF 좌표는 1-based, 양 끝 포함)
for f in cds_list:
    f["length"] = f["end"] - f["start"] + 1

lengths = [f["length"] for f in cds_list]

# 3. 개수, 평균, 최소, 최대 길이
n = len(lengths)
mean_len = sum(lengths) / n
print("CDS 개수:", n)
print("평균 길이:", round(mean_len, 1), "bp")
print("최소 길이:", min(lengths), "bp")
print("최대 길이:", max(lengths), "bp")
print("평균 아미노산 개수 (평균 길이 / 3):", round(mean_len / 3, 1))

# 4. 정방향(+)과 역방향(-) 개수
plus = sum(1 for f in cds_list if f["strand"] == "+")
minus = sum(1 for f in cds_list if f["strand"] == "-")
print("정방향(+):", plus)
print("역방향(-):", minus)

# 5. 가장 긴 CDS 다섯 개
print()
print("가장 긴 CDS 5개:")
longest = sorted(cds_list, key=lambda f: f["length"], reverse=True)[:5]
for f in longest:
    print(f["seqid"], f["start"], f["end"], f["strand"], f["length"], f["attributes"], sep="\t")
