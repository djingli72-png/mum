#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
AI Agent-driven bioinformatics pipeline for fungal effector prediction
and host target screening.

功能：
1. 输入真菌蛋白序列 fasta
2. 自动调用 SignalP、DeepTMHMM、EffectorP 等工具
3. 筛选候选分泌蛋白和候选效应子
4. 与宿主蛋白数据库进行 BLASTp 比对
5. 汇总候选效应子、宿主靶标和注释结果
6. 生成论文可用的结果表格和分析报告

注意：
本代码是科研项目原型，需要本地提前安装相关工具。
"""

import os
import subprocess
import pandas as pd
from pathlib import Path


class BioinfoAgent:
    """
    生物信息学 AI Agent：
    负责调度工具、检查文件、整合结果和生成报告。
    """

    def __init__(self, project_dir):
        self.project_dir = Path(project_dir)
        self.input_dir = self.project_dir / "input"
        self.output_dir = self.project_dir / "output"
        self.tmp_dir = self.project_dir / "tmp"

        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.tmp_dir.mkdir(parents=True, exist_ok=True)

    def run_command(self, command, step_name):
        """
        执行外部生信工具命令。
        """
        print(f"\n[Agent] Running step: {step_name}")
        print(f"[Command] {command}")

        try:
            subprocess.run(command, shell=True, check=True)
            print(f"[Agent] Step finished: {step_name}")
        except subprocess.CalledProcessError as e:
            print(f"[Agent] Error in step: {step_name}")
            print(e)
            raise

    def check_file(self, file_path, description):
        """
        检查文件是否存在。
        """
        file_path = Path(file_path)
        if not file_path.exists():
            raise FileNotFoundError(f"{description} not found: {file_path}")
        print(f"[Agent] Found {description}: {file_path}")


class EffectorPipeline:
    """
    候选效应子筛选流程。
    """

    def __init__(self, agent, fungal_protein_fasta, host_protein_fasta):
        self.agent = agent
        self.fungal_protein_fasta = Path(fungal_protein_fasta)
        self.host_protein_fasta = Path(host_protein_fasta)

        self.signalp_dir = self.agent.output_dir / "01_signalp"
        self.tmhmm_dir = self.agent.output_dir / "02_deeptmhmm"
        self.effectorp_dir = self.agent.output_dir / "03_effectorp"
        self.blast_dir = self.agent.output_dir / "04_blastp"
        self.final_dir = self.agent.output_dir / "05_final_results"

        for d in [
            self.signalp_dir,
            self.tmhmm_dir,
            self.effectorp_dir,
            self.blast_dir,
            self.final_dir,
        ]:
            d.mkdir(parents=True, exist_ok=True)

    def run_signalp(self):
        """
        使用 SignalP 预测信号肽。
        """
        command = (
            f"signalp6 "
            f"--fastafile {self.fungal_protein_fasta} "
            f"--organism eukarya "
            f"--output_dir {self.signalp_dir} "
            f"--format txt"
        )

        self.agent.run_command(command, "SignalP prediction")

    def run_deeptmhmm(self):
        """
        使用 DeepTMHMM 预测跨膜结构域。
        """
        command = (
            f"biolib run DTU/DeepTMHMM "
            f"--fasta {self.fungal_protein_fasta} "
            f"> {self.tmhmm_dir / 'deeptmhmm_result.txt'}"
        )

        self.agent.run_command(command, "DeepTMHMM prediction")

    def run_effectorp(self):
        """
        使用 EffectorP 预测候选效应子。
        """
        command = (
            f"EffectorP.py "
            f"-i {self.fungal_protein_fasta} "
            f"-o {self.effectorp_dir / 'effectorp_result.txt'}"
        )

        self.agent.run_command(command, "EffectorP prediction")

    def make_blast_database(self):
        """
        构建宿主蛋白 BLAST 数据库。
        """
        command = (
            f"makeblastdb "
            f"-in {self.host_protein_fasta} "
            f"-dbtype prot "
            f"-out {self.blast_dir / 'host_protein_db'}"
        )

        self.agent.run_command(command, "Make host BLAST database")

    def run_blastp(self):
        """
        候选效应子与宿主蛋白进行 BLASTp 比对。
        """
        candidate_effector_fasta = self.final_dir / "candidate_effectors.fasta"

        self.agent.check_file(
            candidate_effector_fasta,
            "candidate effector fasta"
        )

        command = (
            f"blastp "
            f"-query {candidate_effector_fasta} "
            f"-db {self.blast_dir / 'host_protein_db'} "
            f"-out {self.blast_dir / 'effector_vs_host_blastp.tsv'} "
            f"-evalue 1e-5 "
            f"-outfmt '6 qseqid sseqid pident length evalue bitscore' "
            f"-num_threads 8 "
            f"-max_target_seqs 10"
        )

        self.agent.run_command(command, "BLASTp effector-host screening")

    def parse_effectorp_result(self):
        """
        解析 EffectorP 结果。
        这里根据常见输出格式写了一个简化版本，
        实际使用时可根据你的 EffectorP 输出文件格式调整。
        """
        effectorp_file = self.effectorp_dir / "effectorp_result.txt"
        self.agent.check_file(effectorp_file, "EffectorP result")

        records = []

        with open(effectorp_file, "r", encoding="utf-8") as f:
            for line in f:
                if line.startswith("#") or line.strip() == "":
                    continue

                parts = line.strip().split()
                if len(parts) < 2:
                    continue

                protein_id = parts[0]
                prediction = parts[1]

                records.append({
                    "Protein_ID": protein_id,
                    "EffectorP_prediction": prediction
                })

        df = pd.DataFrame(records)

        output_file = self.final_dir / "effectorp_parsed.csv"
        df.to_csv(output_file, index=False)

        print(f"[Agent] EffectorP parsed result saved to: {output_file}")

        return df

    def parse_blast_result(self):
        """
        解析 BLASTp 结果。
        """
        blast_file = self.blast_dir / "effector_vs_host_blastp.tsv"
        self.agent.check_file(blast_file, "BLASTp result")

        columns = [
            "Effector_ID",
            "Host_Target_ID",
            "Identity",
            "Alignment_Length",
            "E_value",
            "Bit_score"
        ]

        df = pd.read_csv(
            blast_file,
            sep="\t",
            names=columns
        )

        df = df.sort_values(
            by=["Effector_ID", "Bit_score"],
            ascending=[True, False]
        )

        best_hit = df.groupby("Effector_ID").head(1)

        output_file = self.final_dir / "best_host_targets.csv"
        best_hit.to_csv(output_file, index=False)

        print(f"[Agent] Best host target result saved to: {output_file}")

        return best_hit

    def generate_final_report(self):
        """
        生成简单的 Markdown 报告。
        """
        best_target_file = self.final_dir / "best_host_targets.csv"
        self.agent.check_file(best_target_file, "best host target table")

        df = pd.read_csv(best_target_file)

        report_file = self.final_dir / "AI_agent_effector_report.md"

        total_effectors = df["Effector_ID"].nunique()
        total_targets = df["Host_Target_ID"].nunique()

        with open(report_file, "w", encoding="utf-8") as f:
            f.write("# AI Agent-driven Effector Prediction Report\n\n")

            f.write("## 1. Project Overview\n\n")
            f.write(
                "This project developed an AI Agent-driven bioinformatics workflow "
                "for fungal candidate effector prediction and host target screening. "
                "The pipeline integrates signal peptide prediction, transmembrane "
                "domain filtering, effector prediction, sequence similarity search, "
                "and final result summarization.\n\n"
            )

            f.write("## 2. Main Results\n\n")
            f.write(f"- Number of candidate effectors analyzed: {total_effectors}\n")
            f.write(f"- Number of predicted host target proteins: {total_targets}\n\n")

            f.write("## 3. Top Predicted Effector-Host Target Pairs\n\n")
            f.write(df.head(20).to_markdown(index=False))
            f.write("\n\n")

            f.write("## 4. Scientific Interpretation\n\n")
            f.write(
                "The predicted effector-host target pairs provide candidate molecular "
                "interaction relationships between fungal effectors and host proteins. "
                "Effectors with high BLAST bit scores and biologically relevant host "
                "target annotations can be prioritized for downstream structural "
                "modeling, molecular docking, and experimental validation, including "
                "yeast two-hybrid, BiFC, Co-IP, or transient expression assays.\n"
            )

        print(f"[Agent] Final report saved to: {report_file}")


def main():
    """
    主函数：运行整个 AI Agent 生信分析流程。
    """

    project_dir = "./AI_Effector_Project"

    fungal_protein_fasta = "./AI_Effector_Project/input/fungal_proteins.fasta"
    host_protein_fasta = "./AI_Effector_Project/input/melon_host_proteins.fasta"

    agent = BioinfoAgent(project_dir)

    pipeline = EffectorPipeline(
        agent=agent,
        fungal_protein_fasta=fungal_protein_fasta,
        host_protein_fasta=host_protein_fasta
    )

    agent.check_file(fungal_protein_fasta, "fungal protein fasta")
    agent.check_file(host_protein_fasta, "host protein fasta")

    # Step 1: signal peptide prediction
    pipeline.run_signalp()

    # Step 2: transmembrane domain prediction
    pipeline.run_deeptmhmm()

    # Step 3: effector prediction
    pipeline.run_effectorp()

    # Step 4: parse EffectorP result
    pipeline.parse_effectorp_result()

    # 注意：
    # candidate_effectors.fasta 需要根据 SignalP、DeepTMHMM、EffectorP 结果筛选后生成。
    # 可以手动生成，也可以继续扩展代码自动提取。

    # Step 5: make BLAST database
    pipeline.make_blast_database()

    # Step 6: BLASTp screening
    pipeline.run_blastp()

    # Step 7: parse BLASTp result
    pipeline.parse_blast_result()

    # Step 8: generate report
    pipeline.generate_final_report()


if __name__ == "__main__":
    main()
