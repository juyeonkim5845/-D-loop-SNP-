import os
import main as core


def run_analysis(
    reference_file,
    individual_file,
    start_position,
    end_position,
    output_dir
):
    """
    GUI에서 전달받은 입력 파일과 좌표를 사용해
    전체 D-loop SNP 및 하플로타입 분석을 실행한다.
    """

    os.makedirs(output_dir, exist_ok=True)

    # --------------------------------------------------
    # STEP 1. D-loop 기준 서열 추출
    # --------------------------------------------------

    dloop_file = os.path.join(
        output_dir,
        "reference_dloop.fasta"
    )

    core.extract_dloop(
        reference_file,
        dloop_file,
        start_position,
        end_position
    )

    # --------------------------------------------------
    # STEP 2. FASTA 파일 전처리
    # --------------------------------------------------

    reference_records = core.preprocess_fasta(
        dloop_file
    )

    individual_records = core.preprocess_fasta(
        individual_file
    )

    # D-loop 서열만 분석 대상으로 선택
    individual_records = [
        record
        for record in individual_records
        if record["region"].lower() == "d-loop"
    ]

    # --------------------------------------------------
    # STEP 3. 입력 데이터 검증
    # --------------------------------------------------

    core.validate_input(
        reference_records,
        individual_records
    )

    reference = reference_records[0]

    # --------------------------------------------------
    # STEP 4. 염기서열 정렬
    # --------------------------------------------------

    aligned_sequences = core.align_sequences(
        reference,
        individual_records
    )

    aligned_file = os.path.join(
        output_dir,
        "aligned_sequences.fasta"
    )

    core.save_alignment(
        aligned_sequences,
        aligned_file
    )

    # --------------------------------------------------
    # STEP 5. SNP 위치 탐색
    # --------------------------------------------------

    snp_positions = core.find_snps(
        aligned_sequences
    )

    # --------------------------------------------------
    # STEP 6. 개체별 SNP 분석
    # --------------------------------------------------

    individual_snps = core.analyze_individual_snps(
        aligned_sequences,
        snp_positions
    )

    # --------------------------------------------------
    # STEP 7. 하플로타입 정의
    # --------------------------------------------------

    haplotype_dict, individual_haplotypes = (
        core.assign_haplotypes(
            aligned_sequences,
            snp_positions
        )
    )

    # --------------------------------------------------
    # STEP 8. 개체별 분석 결과 저장
    # --------------------------------------------------

    analysis_file = os.path.join(
        output_dir,
        "haplotype_analysis.csv"
    )

    core.create_analysis_csv(
        individual_records,
        individual_snps,
        individual_haplotypes,
        analysis_file
    )

    # --------------------------------------------------
    # STEP 9. 하플로타입별 요약 저장
    # --------------------------------------------------

    summary_file = os.path.join(output_dir, "haplotype_summary.csv")

    core.create_haplotype_summary(
        haplotype_dict,
        individual_haplotypes,
        snp_positions,
        summary_file
    )

    return {
        "analysis": analysis_file,
        "summary": summary_file,
        "alignment": aligned_file,
        "individual_count": len(individual_records),
        "snp_count": len(snp_positions),
        "haplotype_count": len(haplotype_dict)
    }