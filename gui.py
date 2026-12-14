
import os
import shutil
import threading
import tkinter as tk

from tkinter import ttk, filedialog, messagebox
from tkinterdnd2 import TkinterDnD, DND_FILES

from Bio import SeqIO

from analysis_runner import run_analysis


class DloopAnalyzerGUI:

    def __init__(self, root):

        self.root = root
        self.root.title(
            "D-loop SNP & Haplotype Analyzer"
        )
        self.root.geometry("600x760")
        self.root.minsize(500, 680)

        # 입력 파일 경로
        self.reference_file = None
        self.individual_file = None

        # 분석 결과 경로
        self.output_dir = os.path.join(
            os.path.dirname(os.path.abspath(__file__)),
            "output"
        )

        self.result_files = None

        self.file_ready = False
        self.analysis_running = False

        self.create_widgets()

    # ==================================================
    # GUI 구성
    # ==================================================

    def create_widgets(self):

        # --------------------------------------------------
        # 전체 화면 스크롤 영역
        # --------------------------------------------------

        # 스크롤바
        scrollbar = ttk.Scrollbar(
            self.root,
            orient="vertical"
        )
        scrollbar.pack(
            side="right",
            fill="y"
        )

        # Canvas
        canvas = tk.Canvas(
            self.root,
            highlightthickness=0,
            yscrollcommand=scrollbar.set
        )
        canvas.pack(
            side="left",
            fill="both",
            expand=True
        )

        scrollbar.config(
            command=canvas.yview
        )

        # 실제 GUI가 배치될 프레임
        main_frame = ttk.Frame(
            canvas,
            padding=25
        )

        # Canvas 내부에 main_frame 배치
        canvas_window = canvas.create_window(
            (0, 0),
            window=main_frame,
            anchor="nw"
        )

        # 내용물 크기에 맞춰 스크롤 범위 자동 조정
        def update_scroll_region(event):
            canvas.configure(
                scrollregion=canvas.bbox("all")
            )

        main_frame.bind(
            "<Configure>",
            update_scroll_region
        )

        # 창 너비에 맞춰 내부 프레임 너비 조정
        def resize_canvas(event):
            canvas.itemconfig(
                canvas_window,
                width=event.width
            )

        canvas.bind(
            "<Configure>",
            resize_canvas
        )

        # 마우스 휠 스크롤 (Windows)
        def on_mousewheel(event):
            canvas.yview_scroll(
                int(-1 * (event.delta / 120)),
                "units"
            )

        canvas.bind_all(
            "<MouseWheel>",
            on_mousewheel
        )

        # 제목
        ttk.Label(
            main_frame,
            text="D-loop SNP & Haplotype Analyzer",
            font=("Arial", 18, "bold")
        ).pack(anchor="w", pady=(0, 5))

        ttk.Label(
            main_frame,
            text="FASTA 기반 SNP 및 하플로타입 분석 도구",
            foreground="gray"
        ).pack(anchor="w", pady=(0, 20))

        # --------------------------------------------------
        # STEP 1. 파일 입력
        # --------------------------------------------------

        self.create_section(
            main_frame,
            "STEP 1. FASTA 파일 입력"
        )

        self.drop_frame = tk.Frame(
            main_frame,
            height=100,
            relief="groove",
            borderwidth=2,
            bg="#F5F7FA"
        )
        self.drop_frame.pack(fill="x", pady=10)
        self.drop_frame.pack_propagate(False)

        self.drop_label = tk.Label(
            self.drop_frame,
            text=(
                "파일을 이곳에 끌어다 놓으세요.\n\n"
                "reference.fasta\n"
                "individuals.fasta"
            ),
            bg="#F5F7FA",
            fg="#333333",
            font=("Arial", 11),
            justify="center"
        )
        self.drop_label.pack(
            expand=True,
            fill="both"
        )

        # 드래그 앤 드롭 등록
        self.drop_frame.drop_target_register(
            DND_FILES
        )
        self.drop_frame.dnd_bind(
            "<<Drop>>",
            self.on_drop
        )

        self.drop_label.drop_target_register(
            DND_FILES
        )
        self.drop_label.dnd_bind(
            "<<Drop>>",
            self.on_drop
        )

        # 파일 선택 버튼
        file_button_frame = ttk.Frame(main_frame)
        file_button_frame.pack(fill="x", pady=5)

        ttk.Button(
            file_button_frame,
            text="기준 서열 선택",
            command=self.select_reference
        ).pack(side="left", expand=True, fill="x", padx=3)

        ttk.Button(
            file_button_frame,
            text="개체 서열 선택",
            command=self.select_individuals
        ).pack(side="left", expand=True, fill="x", padx=3)

        # 파일 상태 표시
        self.reference_status = ttk.Label(
            main_frame,
            text="기준 서열: 미입력",
            foreground="gray"
        )
        self.reference_status.pack(anchor="w", pady=2)

        self.individual_status = ttk.Label(
            main_frame,
            text="개체 서열: 미입력",
            foreground="gray"
        )
        self.individual_status.pack(anchor="w", pady=2)

        self.file_button = ttk.Button(
            main_frame,
            text="파일 입력 완료",
            command=self.confirm_files,
            state="disabled"
        )
        self.file_button.pack(
            fill="x",
            pady=(10, 20)
        )

        # --------------------------------------------------
        # STEP 2. D-loop 좌표 입력
        # --------------------------------------------------

        self.create_section(
            main_frame,
            "STEP 2. D-loop 영역 설정"
        )

        ttk.Label(
            main_frame,
            text="NCBI에서 확인한 기준 유전체의 좌표를 입력하세요."
        ).pack(anchor="w", pady=(5, 10))

        coordinate_frame = ttk.Frame(main_frame)
        coordinate_frame.pack(fill="x")

        # 시작 위치
        ttk.Label(
            coordinate_frame,
            text="시작 위치"
        ).grid(row=0, column=0, sticky="w", padx=(0, 10))

        self.start_entry = ttk.Entry(coordinate_frame)
        self.start_entry.grid(
            row=0,
            column=1,
            sticky="ew",
            pady=5
        )

        # 종료 위치
        ttk.Label(
            coordinate_frame,
            text="종료 위치"
        ).grid(row=1, column=0, sticky="w", padx=(0, 10))

        self.end_entry = ttk.Entry(coordinate_frame)
        self.end_entry.grid(
            row=1,
            column=1,
            sticky="ew",
            pady=5
        )

        # 분석 시작 버튼 (두 행에 걸쳐 배치)
        self.analysis_button = ttk.Button(
            coordinate_frame,
            text="분석 시작",
            command=self.start_analysis,
            state="disabled"
        )
        self.analysis_button.grid(
            row=0,
            column=2,
            rowspan=2,
            padx=(10, 0),
            sticky="ns"
        )

        # 열 너비 설정
        coordinate_frame.columnconfigure(0, weight=0)
        coordinate_frame.columnconfigure(1, weight=1)
        coordinate_frame.columnconfigure(2, weight=0)


        # --------------------------------------------------
        # STEP 3. 분석 결과
        # --------------------------------------------------

        self.create_section(
            main_frame,
            "STEP 3. 분석 결과"
        )


        # 진행 표시줄
        self.progress = ttk.Progressbar(
            main_frame,
            mode="determinate",
            maximum=100
        )
        self.progress.pack(
            fill="x",
            pady=5
        )

        # 진행 상태 메시지
        self.message_label = ttk.Label(
            main_frame,
            text="대기 중",
            foreground="gray"
        )
        self.message_label.pack(
            anchor="w",
            pady=(5, 15)
        )

        # 결과 파일 다운로드 버튼
        self.download_button = ttk.Button(
            main_frame,
            text="결과 파일 다운로드",
            command=self.download_results,
            state="disabled"
        )
        self.download_button.pack(
            fill="x",
            pady=5
        )

    # ==================================================
    # 공통 섹션 제목
    # ==================================================

    def create_section(self, parent, title):

        ttk.Label(
            parent,
            text=title,
            font=("Arial", 12, "bold")
        ).pack(anchor="w", pady=(10, 5))

        ttk.Separator(
            parent,
            orient="horizontal"
        ).pack(fill="x", pady=5)

    # ==================================================
    # 파일 드래그 앤 드롭
    # ==================================================

    def on_drop(self, event):

        try:
            paths = self.root.tk.splitlist(
                event.data
            )

            for path in paths:
                self.register_file(path)

            self.update_file_status()

        except Exception as error:
            messagebox.showerror(
                "파일 입력 오류",
                str(error)
            )

    # ==================================================
    # 파일 역할 구분
    # ==================================================

    def register_file(self, path):

        if not os.path.isfile(path):
            raise ValueError(
                f"파일을 찾을 수 없습니다:\n{path}"
            )

        filename = os.path.basename(path).lower()

        if filename == "reference.fasta":
            self.reference_file = path

        elif filename == "individuals.fasta":
            self.individual_file = path

        else:
            raise ValueError(
                "지원하지 않는 파일명입니다.\n\n"
                "다음 두 파일을 입력하세요.\n"
                "- reference.fasta\n"
                "- individuals.fasta"
            )

        # 새 파일 입력 시 이전 분석 결과 무효화
        self.file_ready = False
        self.result_files = None

        self.analysis_button.config(
            state="disabled"
        )
        self.download_button.config(
            state="disabled"
        )


    # ==================================================
    # 파일 선택 창
    # ==================================================

    def select_reference(self):

        path = filedialog.askopenfilename(
            title="기준 유전체 FASTA 선택",
            filetypes=[
                ("FASTA files", "*.fasta *.fa *.fna"),
                ("All files", "*.*")
            ]
        )

        if path:
            self.register_file(path)
            self.update_file_status()

    def select_individuals(self):

        path = filedialog.askopenfilename(
            title="개체별 FASTA 선택",
            filetypes=[
                ("FASTA files", "*.fasta *.fa *.fna"),
                ("All files", "*.*")
            ]
        )

        if path:
            self.register_file(path)
            self.update_file_status()

    # ==================================================
    # 파일 상태 표시
    # ==================================================

    def update_file_status(self):

        if self.reference_file:
            self.reference_status.config(
                text=(
                    "기준 서열: "
                    + os.path.basename(self.reference_file)
                ),
                foreground="green"
            )

        else:
            self.reference_status.config(
                text="기준 서열: 미입력",
                foreground="gray"
            )

        if self.individual_file:
            self.individual_status.config(
                text=(
                    "개체 서열: "
                    + os.path.basename(self.individual_file)
                ),
                foreground="green"
            )

        else:
            self.individual_status.config(
                text="개체 서열: 미입력",
                foreground="gray"
            )

        if self.reference_file and self.individual_file:
            self.file_button.config(
                state="normal"
            )
        else:
            self.file_button.config(
                state="disabled"
            )

    # ==================================================
    # STEP 1. 파일 입력 완료
    # ==================================================

    def confirm_files(self):

        try:
            # 기준 서열 개수 검사
            reference_records = list(
                SeqIO.parse(
                    self.reference_file,
                    "fasta"
                )
            )

            if len(reference_records) != 1:
                raise ValueError(
                    "기준 FASTA에는 하나의 서열만 있어야 합니다."
                )

            # 개체 서열 개수 검사
            individual_records = list(
                SeqIO.parse(
                    self.individual_file,
                    "fasta"
                )
            )

            if len(individual_records) == 0:
                raise ValueError(
                    "개체 FASTA에 서열이 없습니다."
                )

            self.file_ready = True

            self.analysis_button.config(
                state="normal"
            )

            messagebox.showinfo(
                "파일 입력 완료",
                (
                    f"기준 서열: {len(reference_records)}개\n"
                    f"개체 서열: {len(individual_records)}개"
                )
            )

        except Exception as error:

            self.file_ready = False

            messagebox.showerror(
                "파일 검증 실패",
                str(error)
            )

    # ==================================================
    # STEP 2. 분석 실행
    # ==================================================

    def start_analysis(self):

        if not self.file_ready:
            messagebox.showwarning(
                "입력 확인",
                "먼저 파일 입력을 완료하세요."
            )
            return

        try:
            start_position = int(
                self.start_entry.get().strip()
            )

            end_position = int(
                self.end_entry.get().strip()
            )

            if start_position < 1:
                raise ValueError(
                    "시작 위치는 1 이상이어야 합니다."
                )

            if end_position < start_position:
                raise ValueError(
                    "종료 위치는 시작 위치보다 커야 합니다."
                )

        except ValueError as error:

            messagebox.showerror(
                "좌표 입력 오류",
                str(error)
            )
            return

        self.analysis_running = True

        self.analysis_button.config(
            state="disabled"
        )
        self.file_button.config(
            state="disabled"
        )
        self.download_button.config(
            state="disabled"
        )

        self.progress.start(1)

        self.message_label.config(
            text="염기서열 분석을 실행하고 있습니다...",
            foreground="blue"
        )

        # GUI가 멈추지 않도록 별도 스레드에서 실행
        thread = threading.Thread(
            target=self.analysis_worker,
            args=(
                start_position,
                end_position
            ),
            daemon=True
        )

        thread.start()

    # ==================================================
    # 분석 작업
    # ==================================================

    def analysis_worker(
        self,
        start_position,
        end_position
    ):

        try:

            result = run_analysis(
                reference_file=self.reference_file,
                individual_file=self.individual_file,
                start_position=start_position,
                end_position=end_position,
                output_dir=self.output_dir
            )

            self.root.after(
                0,
                lambda: self.analysis_success(result)
            )

        except Exception as error:

            self.root.after(
                0,
                lambda msg=str(error): self.analysis_failed(msg)
            )

    # ==================================================
    # 분석 성공
    # ==================================================

    def analysis_success(self, result):

        self.progress.stop()
        self.analysis_running = False

        self.result_files = [
            result["analysis"],
            result["summary"],
            result["alignment"]
        ]

        self.download_button.config(
            state="normal"
        )

        self.analysis_button.config(
            state="normal"
        )

        self.file_button.config(
            state="normal"
        )

        # self.result_status.config(
        #     text=(
        #         f"분석 개체 수: {result['individual_count']}\n"
        #         f"SNP 위치 수: {result['snp_count']}\n"
        #         f"하플로타입 수: {result['haplotype_count']}"
        #     ),
        #     foreground="green"
        # )

        self.message_label.config(
            text="분석이 정상적으로 완료되었습니다.",
            foreground="green"
        )

        messagebox.showinfo(
            "분석 완료",
            "SNP 및 하플로타입 분석이 완료되었습니다."
        )

    # ==================================================
    # 분석 실패
    # ==================================================

    def analysis_failed(self, error_message):

        self.progress.stop()
        self.analysis_running = False

        self.analysis_button.config(
            state="normal"
        )

        self.file_button.config(
            state="normal"
        )

        self.message_label.config(
            text="분석 중 오류가 발생했습니다.",
            foreground="red"
        )

        messagebox.showerror(
            "분석 실패",
            error_message
        )

    # ==================================================
    # STEP 3. 결과 파일 저장
    # ==================================================

    def download_results(self):

        if not self.result_files:
            messagebox.showwarning(
                "결과 없음",
                "먼저 분석을 완료하세요."
            )
            return

        destination = filedialog.askdirectory(
            title="결과 파일을 저장할 폴더 선택"
        )

        if not destination:
            return

        try:

            for source in self.result_files:

                shutil.copy2(
                    source,
                    os.path.join(
                        destination,
                        os.path.basename(source)
                    )
                )

            messagebox.showinfo(
                "저장 완료",
                (
                    "다음 결과 파일을 저장했습니다.\n\n"
                    "haplotype_analysis.csv\n"
                    "haplotype_summary.csv\n"
                    "aligned_sequences.fasta"
                )
            )

        except Exception as error:

            messagebox.showerror(
                "저장 오류",
                str(error)
            )


# ======================================================
# 프로그램 실행
# ======================================================

if __name__ == "__main__":

    root = TkinterDnD.Tk()

    app = DloopAnalyzerGUI(root)

    root.mainloop()
