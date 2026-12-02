import random


def count_kmers(L, k):
    """길이 L인 서열에 들어 있는 k-mer(겹침 허용)의 개수를 돌려준다."""
    if k <= 0:
        raise ValueError("k는 1 이상이어야 합니다")
    if L < 0:
        raise ValueError("L은 0 이상이어야 합니다")
    if k > L:
        return 0          # 길이 k인 창이 서열 안에 한 번도 들어가지 못함
    return L - k + 1


def count_by_sliding(seq, k):
    """공식 없이, 실제 서열에서 k-mer를 하나씩 잘라 세어 본다."""
    count = 0
    i = 0
    while i + k <= len(seq):
        kmer = seq[i:i + k]
        if len(kmer) == k:
            count = count + 1
        i = i + 1
    return count


# 1) 손으로 계산한 값과 비교: (L, k, 기댓값)
hand_cases = [
    (10, 5, 6),   # kmers.py 예제: TATGGGGTGC, k=5 -> 6개
    (10, 1, 10),  # 염기 하나하나가 1-mer
    (10, 10, 1),  # 서열 전체가 k-mer 1개
    (10, 11, 0),  # k > L
    (3, 2, 2),    # ACG -> AC, CG
    (0, 3, 0),    # 빈 서열
]

print("[1] 손 계산 vs 함수")
for L, k, expected in hand_cases:
    result = count_kmers(L, k)
    mark = "OK" if result == expected else "FAIL"
    print(f"  L={L:3d} k={k:3d}  손계산={expected:3d}  함수={result:3d}  {mark}")
    assert result == expected

# 2) 실제 무작위 서열을 만들어 슬라이딩 윈도우로 센 값과 비교
print("[2] 실제 서열로 센 값 vs 함수")
random.seed(0)
n_checked = 0
for L in range(0, 31):
    seq = "".join(random.choice("ACGT") for _ in range(L))
    for k in range(1, 36):           # k > L 인 경우도 포함
        assert count_by_sliding(seq, k) == count_kmers(L, k), (L, k)
        n_checked = n_checked + 1
print(f"  {n_checked}개 (L, k) 조합 모두 일치")

# 3) 잘못된 k 처리
print("[3] k <= 0")
try:
    count_kmers(10, 0)
except ValueError as e:
    print("  ValueError:", e)
