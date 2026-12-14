
# ============================================================
# 하플로타입 분석 프로그램
#
# 주요 기능
# 1. FASTA 파일 읽기 및 전처리
# 2. 기준 서열과 개체별 서열의 다중서열정렬
# 3. SNP 위치 탐색
# 4. 하플로타입 정의 및 식별자 부여
# 5. CSV 파일 생성
#
# 사용 라이브러리
# Biopython, pandas
# ============================================================


# ------------------------------------------------------------
# 0. 라이브러리 불러오기
# ------------------------------------------------------------

import os
import pandas as pd

from io import StringIO
from Bio import SeqIO
from Bio import Align
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# ------------------------------------------------------------
# 1. 사용자 정의 함수
# ------------------------------------------------------------

def extract_dloop(
    reference_file,
    dloop_file,
    start_position,
    end_position
):
    """
    전체 미토콘드리아 유전체에서 D-loop 영역을 추출한다.
    좌표는 1-based이며 시작과 끝을 모두 포함한다.
    """

    records = list(SeqIO.parse(reference_file, "fasta"))

    if len(records) != 1:
        raise ValueError(
            "기준 FASTA에는 하나의 서열만 있어야 합니다."
        )

    reference = records[0]

    if start_position < 1:
        raise ValueError("시작 위치는 1 이상이어야 합니다.")

    if end_position < start_position:
        raise ValueError("종료 위치는 시작 위치보다 커야 합니다.")

    if end_position > len(reference.seq):
        raise ValueError(
            f"종료 위치가 기준 서열 길이({len(reference.seq)} bp)를 초과합니다."
        )

    dloop_sequence = reference.seq[
        start_position - 1 : end_position
    ]

    expected_length = end_position - start_position + 1

    if len(dloop_sequence) != expected_length:
        raise ValueError("D-loop 서열 길이가 예상과 다릅니다.")

    dloop_record = SeqRecord(
        dloop_sequence,
        id="REFERENCE",
        description=" / Phalacrocorax carbo / D-loop"
    )

    SeqIO.write(dloop_record, dloop_file, "fasta")

    return dloop_file


# 1-1. 염기서열 정규화
# 앞뒤 및 내부 공백 제거, 소문자를 대문자로 변경

def normalize_sequence(raw_sequence):

    sequence = "".join(raw_sequence.split())
    sequence = sequence.upper()

    return sequence


# 1-2. DNA 염기서열 유효성 검사
# A, C, G, T 이외의 문자가 포함되어 있는지 확인

def is_valid_dna(sequence):

    valid = True

    if sequence == "":
        valid = False

    for base in sequence:

        if base not in "ACGT":
            valid = False

    return valid


# 1-3. 텍스트 파일 읽기

def read_text(file_path):

    text = ""

    with open(file_path, "r", encoding="utf-8") as input_file:

        for line in input_file:
            text = text + line

    return text


# ------------------------------------------------------------
# 2. FASTA 파일 읽기 및 전처리
# ------------------------------------------------------------

def preprocess_fasta(file_path):

    # 파일 원문 읽기
    raw_text = read_text(file_path)

    # FASTA 레코드 저장
    records = []

    # FASTA 형식으로 파싱
    for record in SeqIO.parse(StringIO(raw_text), "fasta"):

        # 헤더 정보 추출
        header = record.description
        parts = header.split(" / ")

        # 헤더 형식 검사
        if len(parts) != 3:

            print("헤더 형식 오류:", header)
            continue

        individual = parts[0].strip()
        species = parts[1].strip()
        region = parts[2].strip()

        # 염기서열 정규화
        sequence = normalize_sequence(str(record.seq))

        # 염기서열 유효성 검사
        if not is_valid_dna(sequence):

            print("유효하지 않은 염기서열:", individual)
            continue

        # 개체 정보 저장
        records.append({

            "individual": individual,
            "species": species,
            "region": region,
            "sequence": sequence

        })

    return records


# ------------------------------------------------------------
# 3. 입력 데이터 검증
# ------------------------------------------------------------

def validate_input(reference_records, individual_records):

    # 기준 서열 개수 검사
    if len(reference_records) != 1:

        raise ValueError(
            "기준 FASTA 파일에는 하나의 서열만 있어야 합니다."
        )

    if len(individual_records) == 0:

        raise ValueError(
            "유효한 개체 염기서열이 없습니다."
        )

    reference = reference_records[0]

    # 기준 서열과 분석 대상의 종 및 영역 확인
    for record in individual_records:
        if record["region"] != reference["region"]:
            raise ValueError(
                "기준 서열과 개체의 분석 영역이 다릅니다: "
                + record["individual"]
            )

    # 개체 식별자 중복 검사
    individual_ids = [
        record["individual"]
        for record in individual_records
    ]

    if len(individual_ids) != len(set(individual_ids)):

        raise ValueError(
            "중복된 개체 식별자가 존재합니다."
        )


# ------------------------------------------------------------
# 4. 다중서열정렬
# ------------------------------------------------------------

def align_sequences(reference, individual_records):

    # 1. PairwiseAligner 설정
    aligner = Align.PairwiseAligner()

    aligner.mode = "global"

    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1

    # 양 끝의 개체 서열 gap에 페널티를 부여하지 않음
    # 기존 query_left/right_gap_score의 변경된 속성명
    aligner.left_deletion_score = 0
    aligner.right_deletion_score = 0

    # 기준 서열
    reference_sequence = str(reference["sequence"]).upper()
    reference_length = len(reference_sequence)

    # 2. 삽입 서열을 점진적으로 정렬하는 내부 함수
    def progressive_alignment(sequences):

        if not sequences:
            return []

        # 첫 번째 서열을 초기 정렬 결과로 사용
        profile = [sequences[0]]

        # 나머지 서열을 하나씩 추가
        for new_sequence in sequences[1:]:

            row_count = len(profile)
            col_count = len(profile[0])
            seq_length = len(new_sequence)

            gap_score = -3

            # 동적 계획법 행렬
            dp = [
                [0] * (seq_length + 1)
                for _ in range(col_count + 1)
            ]

            traceback = [
                [None] * (seq_length + 1)
                for _ in range(col_count + 1)
            ]

            # 초기값 설정
            for i in range(1, col_count + 1):
                dp[i][0] = i * gap_score
                traceback[i][0] = "U"

            for j in range(1, seq_length + 1):
                dp[0][j] = j * gap_score
                traceback[0][j] = "L"

            # 프로파일 열과 새로운 서열 비교 점수
            def column_score(column_index, base):

                bases = [
                    profile[k][column_index]
                    for k in range(row_count)
                    if profile[k][column_index] != "-"
                ]

                if not bases:
                    return -1

                scores = [
                    2 if existing_base == base else -1
                    for existing_base in bases
                ]

                return sum(scores) / len(scores)

            # 동적 계획법 수행
            for i in range(1, col_count + 1):

                for j in range(1, seq_length + 1):

                    score = column_score(
                        i - 1,
                        new_sequence[j - 1]
                    )

                    diagonal = dp[i - 1][j - 1] + score
                    up = dp[i - 1][j] + gap_score
                    left = dp[i][j - 1] + gap_score

                    best_score = max(diagonal, up, left)

                    dp[i][j] = best_score

                    if best_score == diagonal:
                        traceback[i][j] = "D"

                    elif best_score == up:
                        traceback[i][j] = "U"

                    else:
                        traceback[i][j] = "L"

            # 정렬 경로 역추적
            i = col_count
            j = seq_length

            operations = []

            while i > 0 or j > 0:

                operation = traceback[i][j]

                operations.append(operation)

                if operation == "D":
                    i -= 1
                    j -= 1

                elif operation == "U":
                    i -= 1

                elif operation == "L":
                    j -= 1

            operations.reverse()

            # 기존 프로파일과 새로운 서열 통합
            new_profile = ["" for _ in range(row_count)]
            new_row = ""

            i = 0
            j = 0

            for operation in operations:

                if operation == "D":

                    for k in range(row_count):
                        new_profile[k] += profile[k][i]

                    new_row += new_sequence[j]

                    i += 1
                    j += 1

                elif operation == "U":

                    for k in range(row_count):
                        new_profile[k] += profile[k][i]

                    new_row += "-"

                    i += 1

                elif operation == "L":

                    for k in range(row_count):
                        new_profile[k] += "-"

                    new_row += new_sequence[j]

                    j += 1

            new_profile.append(new_row)

            profile = new_profile

        return profile

    # 3. 기준 서열과 개체 서열 개별 정렬
    individual_alignment_data = {}

    for record in individual_records:

        individual = record["individual"]
        individual_sequence = str(record["sequence"]).upper()

        if individual in individual_alignment_data:
            raise ValueError(
                f"중복된 개체 ID가 존재합니다: {individual}"
            )

        alignment = aligner.align(
            reference_sequence,
            individual_sequence
        )[0]

        coordinates = alignment.coordinates

        aligned_bases = ["-"] * reference_length
        insertions = {}

        # 정렬 좌표 분석
        for i in range(len(coordinates[0]) - 1):

            ref_start = coordinates[0][i]
            ref_end = coordinates[0][i + 1]

            ind_start = coordinates[1][i]
            ind_end = coordinates[1][i + 1]

            ref_length_block = ref_end - ref_start
            ind_length_block = ind_end - ind_start

            # 두 서열 모두 염기가 존재하는 구간
            if ref_length_block > 0 and ind_length_block > 0:

                if ref_length_block != ind_length_block:
                    raise ValueError(
                        "정렬 좌표에서 예상하지 못한 구간이 발견되었습니다."
                    )

                for j in range(ref_length_block):

                    aligned_bases[ref_start + j] = (
                        individual_sequence[ind_start + j]
                    )

            # 기준 서열에만 염기가 존재하는 구간
            elif ref_length_block > 0:

                continue

            # 개체 서열에만 염기가 존재하는 구간
            elif ind_length_block > 0:

                inserted_sequence = individual_sequence[
                    ind_start:ind_end
                ]

                boundary = ref_start

                insertions[boundary] = (
                    insertions.get(boundary, "") + inserted_sequence
                )

        individual_alignment_data[individual] = {
            "bases": aligned_bases,
            "insertions": insertions
        }

    # 4. 기준 서열의 동일 위치에서 발견된 삽입 서열 수집
    insertion_data = {}

    for individual, data in individual_alignment_data.items():

        for boundary, sequence in data["insertions"].items():

            if boundary not in insertion_data:
                insertion_data[boundary] = {}

            insertion_data[boundary][individual] = sequence

    # 5. 삽입 위치별 점진적 정렬 수행
    insertion_alignments = {}

    for boundary, sequences in insertion_data.items():

        individuals = list(sequences.keys())
        insertion_sequences = list(sequences.values())

        aligned_insertions = progressive_alignment(
            insertion_sequences
        )

        insertion_alignments[boundary] = {}

        for individual, aligned_sequence in zip(
            individuals,
            aligned_insertions
        ):

            insertion_alignments[boundary][individual] = (
                aligned_sequence
            )

    # 6. 최종 정렬 결과 생성
    aligned_sequences = {}

    # 기준 서열 정렬
    aligned_reference = ""

    for position in range(reference_length + 1):

        insertion_width = 0

        if position in insertion_alignments:

            insertion_width = len(
                next(iter(insertion_alignments[position].values()))
            )

        aligned_reference += "-" * insertion_width

        if position < reference_length:

            aligned_reference += reference_sequence[position]

    aligned_sequences["REF"] = aligned_reference

    # 개체별 정렬
    for individual, data in individual_alignment_data.items():

        aligned_individual = ""

        for position in range(reference_length + 1):

            insertion_width = 0

            if position in insertion_alignments:

                aligned_insertion = insertion_alignments[position]

                insertion_width = len(
                    next(iter(aligned_insertion.values()))
                )

                inserted_sequence = aligned_insertion.get(
                    individual,
                    "-" * insertion_width
                )

                aligned_individual += inserted_sequence

            if position < reference_length:

                aligned_individual += data["bases"][position]

        aligned_sequences[individual] = aligned_individual

    # 7. 정렬 결과 길이 확인
    alignment_lengths = {
        len(sequence)
        for sequence in aligned_sequences.values()
    }

    if len(alignment_lengths) != 1:

        raise ValueError(
            "정렬된 염기서열의 길이가 일치하지 않습니다."
        )

    print("정렬 완료!")
    print("분석 개체 수:", len(individual_alignment_data))
    print("정렬 서열 길이:", len(aligned_reference))

    return aligned_sequences


# ------------------------------------------------------------
# 5. 정렬 결과 저장
# ------------------------------------------------------------

def save_alignment(aligned_sequences, output_file):

    records = []

    for individual, sequence in aligned_sequences.items():

        record = SeqRecord(
            Seq(sequence),
            id=individual,
            description=""
        )

        records.append(record)

    SeqIO.write(
        records,
        output_file,
        "fasta"
    )


# ------------------------------------------------------------
# 6. SNP 위치 탐색
# ------------------------------------------------------------

def find_snps(aligned_sequences):

    reference = aligned_sequences["REF"]

    # 개체별 염기서열만 추출
    individuals = {
        individual: sequence
        for individual, sequence in aligned_sequences.items()
        if individual != "REF"
    }

    snp_positions = []

    # 기준 서열의 실제 위치
    reference_position = 0

    # 정렬된 염기서열의 각 열 비교
    for alignment_position in range(len(reference)):

        reference_base = reference[alignment_position]

        # 기준 서열에 gap이 아닌 염기가 존재하면
        # 실제 기준 서열 위치 증가
        if reference_base != "-":
            reference_position += 1

        # 기준 서열이 gap인 열은 이번 SNP 분석에서 제외
        if reference_base not in "ACGT":
            continue

        # 각 개체에서 관찰되는 염기 수집
        bases = set()

        for sequence in individuals.values():

            base = sequence[alignment_position]

            if base in "ACGT":
                bases.add(base)

        # 두 종류 이상의 염기가 관찰되면 SNP 후보
        if len(bases) >= 2:

            snp_positions.append({

                "alignment_position": alignment_position,

                "reference_position": reference_position,

                "reference_base": reference_base

            })

    return snp_positions


# ------------------------------------------------------------
# 7. 개체별 SNP 분석
# ------------------------------------------------------------

def analyze_individual_snps(aligned_sequences, snp_positions):

    reference = aligned_sequences["REF"]

    results = {}

    for individual, sequence in aligned_sequences.items():

        if individual == "REF":
            continue

        individual_snps = []

        # 전체 SNP 위치를 순회
        for snp in snp_positions:

            alignment_position = snp["alignment_position"]

            reference_base = reference[alignment_position]

            individual_base = sequence[alignment_position]

            # 분석 가능한 염기인지 확인
            if individual_base not in "ACGT":
                continue

            # 기준 서열과 다른 염기인 경우
            if individual_base != reference_base:

                individual_snps.append(
                    snp["reference_position"]
                )

        results[individual] = individual_snps

    return results


# ------------------------------------------------------------
# 8. 하플로타입 정의 및 식별자 부여
# ------------------------------------------------------------

def assign_haplotypes(aligned_sequences, snp_positions):

    # 기준 서열 제외
    individuals = {
        individual: sequence
        for individual, sequence in aligned_sequences.items()
        if individual != "REF"
    }

    # 개체별 SNP 패턴 저장
    individual_patterns = {}

    for individual, sequence in individuals.items():

        pattern = []

        # SNP 위치의 염기 조합 추출
        for snp in snp_positions:

            alignment_position = snp["alignment_position"]

            base = sequence[alignment_position]

            pattern.append(base)

        # SNP 위치에 결측 또는 gap이 있는지 확인
        if any(base not in "ACGT" for base in pattern):

            individual_patterns[individual] = None

        else:

            individual_patterns[individual] = tuple(pattern)

    # 서로 다른 SNP 패턴 추출
    unique_patterns = sorted({

        pattern
        for pattern in individual_patterns.values()
        if pattern is not None

    })

    # 하플로타입 식별자 부여
    haplotype_dict = {}

    for index, pattern in enumerate(unique_patterns):

        haplotype_id = f"H{index + 1}"

        haplotype_dict[pattern] = haplotype_id

    # 개체별 하플로타입 저장
    individual_haplotypes = {}

    for individual, pattern in individual_patterns.items():

        if pattern is None:

            individual_haplotypes[individual] = "UNRESOLVED"

        else:

            individual_haplotypes[individual] = (
                haplotype_dict[pattern]
            )

    return haplotype_dict, individual_haplotypes


# ------------------------------------------------------------
# 9. 개체별 분석 결과 CSV 생성
# ------------------------------------------------------------

def create_analysis_csv(
    individual_records,
    individual_snps,
    individual_haplotypes,
    output_file
):

    results = []

    for record in individual_records:

        individual = record["individual"]

        snps = individual_snps[individual]

        haplotype = individual_haplotypes[individual]

        # 분석 결과 저장
        results.append({

            "individual": individual,

            "species": record["species"],

            "region": record["region"],

            "SNP_count": len(snps),

            "SNP_positions": ";".join(
                map(str, snps)
            ),

            "haplotype_count": (
                1 if haplotype != "UNRESOLVED" else 0
            ),

            "haplotype_type": haplotype

        })

    # DataFrame 생성
    df = pd.DataFrame(results)

    # CSV 파일 저장
    df.to_csv(
        output_file,
        index=False,
        encoding="utf-8-sig"
    )

    return df


# ------------------------------------------------------------
# 10. 하플로타입별 요약 CSV 생성
# ------------------------------------------------------------

def create_haplotype_summary(
    haplotype_dict,
    individual_haplotypes,
    snp_positions,
    output_file
):
    results = []

    for pattern, haplotype_id in haplotype_dict.items():

        # 해당 하플로타입에 속하는 개체 추출
        members = [

            individual

            for individual, haplotype
            in individual_haplotypes.items()

            if haplotype == haplotype_id

        ]

        results.append({

            "haplotype_type": haplotype_id,

            "individual_count": len(members),

            "individuals": ",".join(members),

            # 기존 SNP 염기 배열
            "SNP_pattern": ",".join(pattern),

            # 위치별 기준 염기와 하플로타입 염기 비교
            "SNP_profile": ";".join(

                f"{snp['reference_position']}:"
                f"{snp['reference_base']}>{base}"

                for snp, base in zip(snp_positions, pattern)

            )

        })

    df = pd.DataFrame(results)

    df.to_csv(
        output_file,
        index=False,
        encoding="utf-8-sig"
    )

    return df


# ------------------------------------------------------------
# 11. 전체 프로그램 실행
# ------------------------------------------------------------

def main():

    # 입력 파일 경로
    raw_file = "input/reference.fasta"
    reference_file = "input/reference_dloop.fasta"
    individual_file = "input/individuals.fasta"

    # 출력 폴더 생성
    os.makedirs("output", exist_ok=True)

    print("===== 하플로타입 분석 시작 =====")

    # STEP 1. FASTA 파일 읽기 및 전처리
    print("\n[1] FASTA 파일 전처리")

    extract_dloop(raw_file, reference_file)
    reference_records = preprocess_fasta(
        reference_file
    )

    individual_records = preprocess_fasta(
        individual_file
    )

    # D-loop가 아닌 서열 제외
    individual_records = [
        record for record in individual_records
        if record["region"] == "D-loop"
    ]

    print("D-loop 분석 대상 개체 수:", len(individual_records))
    # FASTA 전처리 결과 확인

    print("\n===== FASTA 입력 데이터 검증 =====")

    for record in individual_records:
        print("개체:", record["individual"])
        print("학명:", record["species"])
        print("영역:", record["region"])
        print("염기서열 길이:", len(record["sequence"]))
        print("유효성:", is_valid_dna(record["sequence"]))
        print("-" * 40)


    # STEP 2. 입력 데이터 검증
    print("\n[2] 입력 데이터 검증")

    validate_input(
        reference_records,
        individual_records
    )

    reference = reference_records[0]

    print("기준 서열:", reference["individual"])

    print("분석 개체 수:", len(individual_records))

    # STEP 3. 다중서열정렬
    print("\n[3] 염기서열 정렬")

    aligned_sequences = align_sequences(
        reference,
        individual_records
    )

    save_alignment(
        aligned_sequences,
        "output/aligned_sequences.fasta"
    )

    print("정렬 완료")

    # STEP 4. SNP 위치 탐색
    print("\n[4] SNP 위치 탐색")

    snp_positions = find_snps(
        aligned_sequences
    )

    print("SNP 위치 수:", len(snp_positions))

    # STEP 5. 개체별 SNP 분석
    individual_snps = analyze_individual_snps(
        aligned_sequences,
        snp_positions
    )

    # STEP 6. 하플로타입 정의
    print("\n[5] 하플로타입 분석")

    haplotype_dict, individual_haplotypes = (
        assign_haplotypes(
            aligned_sequences,
            snp_positions
        )
    )

    print("하플로타입 수:", len(haplotype_dict))

    # STEP 7. 개체별 CSV 생성
    print("\n[6] 개체별 분석 결과 저장")

    analysis_df = create_analysis_csv(
        individual_records,
        individual_snps,
        individual_haplotypes,
        "output/haplotype_analysis.csv"
    )

    # STEP 8. 하플로타입별 요약 CSV 생성
    print("\n[7] 하플로타입별 요약 저장")

    summary_df = create_haplotype_summary(
        haplotype_dict,
        individual_haplotypes,
        snp_positions,
        "output/haplotype_summary.csv"
    )

    # STEP 9. 결과 출력
    print("\n===== 개체별 분석 결과 =====")

    print(analysis_df)

    print("\n===== 하플로타입별 분석 결과 =====")

    print(summary_df)

    print("\n===== 분석 완료 =====")








# 프로그램 실행
if __name__ == "__main__":

    main()
