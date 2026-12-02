# 트리밍 강도에 따른 조립 결과 비교

## 실행한 명령

```bash
cd lab12

# (1) 원본: 트리밍 없이 조립 (doc/shovill_out, 이전에 수행)

# (2) 완화된 트리밍: 실험 과정 8번 (-q 20 -l 50)
fastp -i data/R1.fastq -I data/R2.fastq \
      -o data/R1.trim.fastq -O data/R2.trim.fastq \
      -q 20 -l 50 -j doc/fastp.json -h doc/fastp.html
shovill --outdir doc/shovill_trim_out --R1 data/R1.trim.fastq --R2 data/R2.trim.fastq --cpus 4

# (3) 엄격한 트리밍 (-q 30 -l 100)
fastp -i data/R1.fastq -I data/R2.fastq \
      -o data/R1.strict.fastq -O data/R2.strict.fastq \
      -q 30 -l 100 -j doc/fastp_strict.json -h doc/fastp_strict.html
shovill --outdir doc/shovill_strict_out --R1 data/R1.strict.fastq --R2 data/R2.strict.fastq --cpus 4

# 각 조립 결과의 통계
python3 src/n50.py doc/shovill_out/contigs.fa
python3 src/n50.py doc/shovill_trim_out/contigs.fa
python3 src/n50.py doc/shovill_strict_out/contigs.fa
seqkit stats data/*.fastq
```

## 결과 1: 과제에서 요구한 세 조건

| 조건 | fastp 옵션 | read 개수 (R1+R2) | 염기 수 | contig 개수 | 전체 길이 (bp) | N50 (bp) |
|---|---|---:|---:|---:|---:|---:|
| 원본 | – | 24,960 | 3,744,000 | 12 | 180,912 | 58,878 |
| 완화된 트리밍 | `-q 20 -l 50` | 24,960 | 3,743,904 | 12 | 180,912 | 58,878 |
| 엄격한 트리밍 | `-q 30 -l 100` | 24,960 | 3,743,904 | 12 | 180,912 | 58,878 |

세 결과가 **완전히 똑같다**. 완화된 트리밍과 엄격한 트리밍의 출력 FASTQ는 `cmp`로 비교했을 때
바이트 단위까지 같았다. 원본과의 차이는 어댑터 제거(4개 read, 96 bp)뿐이다.

### 왜 아무 차이가 없는가: fastp의 `-q`는 자르는 옵션이 아니다

- `-q` (`--qualified_quality_phred`)는 "이 값 이상이면 **좋은 염기**로 친다"는 기준일 뿐이다.
  read를 버리는 판단은 `-u` (`--unqualified_percent_limit`, 기본값 40%)와 함께 이루어진다.
  즉, **기준 미만 염기가 40%를 넘는 read만 통째로 버린다.**
- fastp는 `--cut_front`, `--cut_tail`, `--cut_right` 같은 옵션을 켜지 않으면 품질이 낮은 끝부분을
  **잘라내지 않는다.** 따라서 read 길이는 바뀌지 않고, `-l 100`도 걸리는 read가 없다.
- 이 데이터는 Q30 이상 염기 비율이 R1 94.5%, R2 86.1%이다(`doc/fastp_strict.json`).
  Q30 미만 염기가 40%를 넘는 read가 하나도 없어서 `-q 30`으로 바꿔도 버려지는 read가 0개였다.

그래서 "엄격한 트리밍"이 실제로는 트리밍을 거의 하지 않았고, 조립 결과도 같을 수밖에 없다.

## 결과 2 (추가 실험): 실제로 품질 기준으로 잘라내면?

트리밍 강도의 효과를 실제로 보기 위해 슬라이딩 윈도우 트리밍(`--cut_right`, 창 크기 4)을 켰다.
5'→3' 방향으로 창을 옮기다가 창의 평균 품질이 기준보다 낮아지면 **그 지점부터 끝까지** 잘라낸다.
최소 길이는 모두 `-l 100`으로 두었다.

```bash
fastp -i data/R1.fastq -I data/R2.fastq \
      -o data/R1.cutright_q${Q}_l100.fastq -O data/R2.cutright_q${Q}_l100.fastq \
      --cut_right --cut_right_mean_quality ${Q} -q ${Q} -l 100 \
      -j doc/fastp_cutright_q${Q}_l100.json -h doc/fastp_cutright_q${Q}_l100.html
shovill --outdir doc/shovill_cutright_q${Q}_l100_out \
        --R1 data/R1.cutright_q${Q}_l100.fastq --R2 data/R2.cutright_q${Q}_l100.fastq --cpus 4
```

| 조건 | read 개수 (R1+R2) | 남은 염기 수 | 실제 커버리지* | contig 개수 | 전체 길이 (bp) | N50 (bp) |
|---|---:|---:|---:|---:|---:|---:|
| 원본 | 24,960 | 3,744,000 | ≈ 21× | 12 | 180,912 | 58,878 |
| cut_right Q20, l100 | 22,636 | 3,353,157 | ≈ 19× | 12 | 180,691 | 58,878 |
| cut_right Q25, l100 | 9,146 | 1,284,908 | ≈ 7× | 조립 실패 (0) | – | – |
| cut_right Q27, l100 | 3,106 | 422,059 | ≈ 2× | 조립 실패 (0) | – | – |
| cut_right Q30, l100 | 48 | 6,044 | ≈ 0.03× | 조립 실패 (depth 부족) | – | – |

\* 실제 커버리지 = 남은 염기 수 ÷ 조립된 유전체 길이(약 180,912 bp)

- **Q20**: 3' 끝의 저품질 부분과 짧아진 read 약 9%가 빠졌다. N50과 contig 개수는 그대로이고,
  전체 길이만 221 bp 줄었다. 조립이 **좋아지지도 나빠지지도 않았다.**
- **Q25 이상**: read가 급격히 사라졌다. SPAdes는 k-mer 커버리지 히스토그램에서
  "진짜 유전체 k-mer" 봉우리와 "오류 k-mer" 봉우리를 구분해야 한다. 커버리지가 7× 이하로 떨어지면
  이 구분이 되지 않는다(`Invalid kmer coverage histogram` 오류). 결국 contig를 하나도 만들지 못했다.
- **Q30**: 거의 모든 read에서 앞쪽 어딘가에 평균 Q30 미만인 4-염기 창이 하나쯤 있다.
  `--cut_right`는 그 지점부터 뒤를 전부 잘라버리므로 대부분 read가 100 bp 미만이 되어 버려졌다.
  48개만 남아 shovill이 시작 단계에서 멈췄다(`Bad genome depth, need > 10`).

## 고찰: 트리밍은 강할수록 좋은가?

**아니다.** 트리밍 강도와 조립 품질은 비례하지 않는다. 어느 지점까지는 효과가 없거나 작고,
그 지점을 넘으면 오히려 급격히 나빠진다.

1. **약한 트리밍 구간(원본 ~ Q20)**: 변화가 거의 없다. 이 데이터는 이미 품질이 좋다(Q30 이상 86~95%).
   shovill도 조립 전에 Lighter로 read 오류를 고치고, SPAdes는 커버리지가 낮은 오류 k-mer를
   그래프에서 걸러낸다. 그래서 남아 있는 저품질 염기 몇 개가 조립에 거의 영향을 주지 않는다.
2. **강한 트리밍 구간(Q25 이상)**: 데이터 양이 줄어드는 손해가 품질이 좋아지는 이득보다 훨씬 크다.
   - **커버리지 감소**: 원본 커버리지가 약 21×로 넉넉하지 않았다. 그래서 read가 조금만 줄어도 유전체 일부가
     read로 덮이지 않는다. 그러면 contig가 끊기고, 결국 조립 자체가 실패한다.
   - **read 길이 감소**: read가 짧아지면 쓸 수 있는 최대 k-mer 길이가 줄어든다. 그러면 반복 서열을
     넘어가지 못해 contig가 쉽게 끊긴다.
   - **pair 정보 손실**: 한쪽 read가 버려지면 쌍이 깨진다. 그러면 insert size 정보로 contig를
     이어 붙이는 데 쓸 수 있는 쌍이 줄어든다.
3. **옵션의 의미를 확인해야 한다**: `-q 30 -l 100`처럼 숫자만 키워도 도구가 그 옵션을 어떻게 쓰는지에 따라
   아무 일도 일어나지 않을 수 있다(결과 1). 실제로는 `--cut_right`처럼 같은 Q30이라도 방식에 따라
   데이터를 거의 다 버릴 수도 있다(결과 2). 트리밍 후에는 항상 남은 read 수와 염기 수를 확인해야 한다.

**결론**: 이 데이터에서 가장 좋은 선택은 원본 또는 약한 트리밍(Q20 수준)이다. 트리밍의 목적은
"오류를 최대한 없애는 것"이 아니다. "조립에 충분한 커버리지와 read 길이를 남기면서 명백한 오류와
어댑터만 제거하는 것"이다.
