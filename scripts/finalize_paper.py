from __future__ import annotations

from copy import deepcopy
from pathlib import Path

from docx import Document
from docx.oxml.ns import qn
from docx.text.paragraph import Paragraph

ROOT = Path(__file__).resolve().parents[1]
DOCX = ROOT / "output" / "word" / "电磁场课程论文_六章版_工科插图版.docx"


def find_paragraph(doc: Document, prefix: str) -> Paragraph:
    matches = [p for p in doc.paragraphs if p.text.startswith(prefix)]
    if len(matches) != 1:
        raise RuntimeError(f"Expected one paragraph starting with {prefix!r}, found {len(matches)}")
    return matches[0]


def find_paragraph_containing(doc: Document, needle: str) -> Paragraph:
    matches = [p for p in doc.paragraphs if needle in p.text]
    if len(matches) != 1:
        raise RuntimeError(f"Expected one paragraph containing {needle!r}, found {len(matches)}")
    return matches[0]


def find_paragraph_by_prefix_and_contains(doc: Document, prefix: str, needle: str) -> Paragraph:
    matches = [p for p in doc.paragraphs if p.text.startswith(prefix) and needle in p.text]
    if len(matches) != 1:
        raise RuntimeError(
            f"Expected one paragraph starting with {prefix!r} and containing {needle!r}, "
            f"found {len(matches)}"
        )
    return matches[0]
def find_title_paragraph(doc: Document) -> Paragraph:
    matches = [p for p in doc.paragraphs if p.text.startswith(("班级", "学院"))]
    if len(matches) != 1:
        raise RuntimeError(f"Expected one title metadata paragraph, found {len(matches)}")
    return matches[0]


def replace_in_run(paragraph: Paragraph, old: str, new: str) -> bool:
    if any(new in run.text for run in paragraph.runs) or new in paragraph.text:
        return False
    matches = [run for run in paragraph.runs if old in run.text]
    if len(matches) != 1:
        raise RuntimeError(
            f"Expected one run containing {old!r} in paragraph {paragraph.text[:80]!r}, "
            f"found {len(matches)}"
        )
    matches[0].text = matches[0].text.replace(old, new, 1)
    return True


def replace_run_exact(paragraph: Paragraph, old: str, new: str) -> bool:
    if any(run.text == new for run in paragraph.runs):
        return False
    matches = [run for run in paragraph.runs if run.text == old]
    if len(matches) != 1:
        raise RuntimeError(
            f"Expected one exact run {old[:80]!r} in paragraph {paragraph.text[:80]!r}, "
            f"found {len(matches)}"
        )
    matches[0].text = new
    return True


def replace_paragraph_with_text(paragraph: Paragraph, text: str) -> bool:
    if paragraph.text == text:
        return False
    first_run = paragraph.runs[0] if paragraph.runs else None
    rpr = deepcopy(first_run._r.rPr) if first_run is not None and first_run._r.rPr is not None else None
    for child in list(paragraph._p):
        if child.tag != qn("w:pPr"):
            paragraph._p.remove(child)
    run = paragraph.add_run(text)
    if rpr is not None:
        run._r.insert(0, rpr)
    return True


def main() -> None:
    doc = Document(DOCX)
    changes: list[str] = []

    title_paragraph = find_title_paragraph(doc)
    title_text = (
        "学院　电子信息与通信学院　班级　电信创新2402班\n"
        "成员　朱浩升　向宇涵　陈侃侃　鱼智浩　郝子轩\n"
        "学号（按成员顺序）　________　________　________　________　________"
    )
    if replace_paragraph_with_text(title_paragraph, title_text):
        changes.append("封面填写学院、班级和五名组员，保留学号填写位")

    # Abstract: distinguish archived statistics from the COMSOL 6.4 re-solve.
    p = find_paragraph(doc, "摘　要")
    if replace_in_run(
        p,
        "误差为 0.54%。共焦壳长 80\u00a0m",
        "误差为 0.54%。误差统计取自原算例导出数据；COMSOL 6.4 另重算两个模型。共焦壳长 80 m",
    ):
        changes.append("摘要补充数据来源")
    if replace_in_run(
        p,
        "两种壳厚分布对感应场的影响主要体现在艇体两端。",
        "两种壳厚分布对感应场的影响主要体现在艇体两端。文献对比仅支持趋势一致，尚未验证 91% 条件的定量复现。",
    ):
        changes.append("摘要补充定量复现边界")

    # Eq. (6): avoid ambiguity between Legendre degree and differential-equation order.
    p = find_paragraph(doc, "均匀外场的磁标势是 x、y、z 的线性组合。")
    if replace_in_run(
        p,
        "分离变量后得到一阶勒让德径向方程",
        "分离变量后得到次数 n = 1 的关联勒让德径向方程，其中 m = 0 或 1",
    ):
        changes.append("式(6)前说明改为次数 n=1、m=0 或 1")

    # Measurement lines and reference definition for Eq. (11).
    p = find_paragraph_containing(doc, "按 COMSOL 导出的 N 个坐标匹配参考值")
    if replace_in_run(
        p,
        "纵向测线（y = 0）和横向测线（x = 0）均位于 z = 9\u00a0m 平面内。",
        "第 4 章的纵向测线（y = 0）和横向测线（x = 0）均位于 z = 9\u00a0m 平面内。",
    ):
        changes.append("第 3.2 节限定 z=9 m 基准测线")
    if replace_in_run(p, "记第 i 点解析解为 ", "记第 i 点参考值为 "):
        changes.append("式(11)前将 b_i 统一定义为参考值")
    if replace_in_run(p, "，数值解与解析解之差为 ", "（本章取解析解），数值解与解析解之差为 "):
        changes.append("第 4 章明确 b_i 取解析解")

    p = find_paragraph(doc, "RMSE 的单位为 nT。")
    if replace_run_exact(
        p,
        "RMSE 的单位为 nT。相对误差 ε",
        "RMSE 的单位为 nT。本章以解析场范数为分母计算相对误差 ε",
    ):
        changes.append("式(11)后明确本章相对误差分母")
    if replace_run_exact(
        p,
        " 以整条测线或整个观测面的解析场范数为分母，可避免单个分量接近零时相对误差骤增。",
        "，可避免单个分量接近零时相对误差骤增。第 5.3、5.4 节将 b_i 分别取无围壳模型和理想均匀外场下的结果，同一式的结果改称“相对差异”。",
    ):
        changes.append("式(11)后统一误差与相对差异的参照对象")

    # Data provenance for archived DOF values.
    p = find_paragraph(doc, "表 3　球壳基准中一阶网格加密结果")
    new_caption = "表 3　球壳基准中一阶网格加密结果及 COMSOL 二阶单元结果（COMSOL 行自由度据原项目汇总）"
    if p.runs[0].text != new_caption:
        p.runs[0].text = new_caption
        changes.append("表 3 注明 COMSOL 自由度来源")

    p = find_paragraph(doc, "表 5　共焦椭球壳 COMSOL 解相对解析解的误差")
    new_caption = "表 5　共焦椭球壳 COMSOL 解相对解析解的误差（统计数据据原项目汇总）"
    if p.runs[0].text != new_caption:
        p.runs[0].text = new_caption
        changes.append("表 5 删除不可复核的精确自由度并注明数据来源")

    # Figure 6 and surrounding text: identify the comparison objects and metric.
    p = find_paragraph(doc, "图 6　两种壳厚分布下的 COMSOL 纵向测线垂向分量")
    new_caption = "图 6　两种壳厚分布下的 COMSOL 纵向测线垂向分量（ψ = 45°；比较对象为等厚壳数值解与共焦壳解析解）"
    if p.runs[0].text != new_caption:
        p.runs[0].text = new_caption
        changes.append("图 6 图注补充比较对象")

    p = find_paragraph_containing(doc, "RMSE 为 259.13")
    new_text = (
        "以共焦壳解析解为参照，等厚壳数值解的三分量综合相对差异为 14.12%，RMSE 为 259.13\u00a0nT。"
        "该百分数由式 (11) 对三分量合成计算，不是图 6 两条曲线的直接视觉差。"
        "表 5 比较的是同一共焦壳的解析解与 COMSOL 解，不包含壁厚变化。"
    )
    if p.runs[0].text != new_text:
        p.runs[0].text = new_text
        changes.append("第 4.4 节区分 14.12% 的统计定义与图 6 曲线")

    # Chapter 5 opening should cover both sections 4.1-4.3 and 4.4.
    p = find_paragraph_containing(doc, "考察不同条件下曲线的变化")
    new_text = (
        "第 4 章先比较相同模型下的解析解与数值解，再考察壁厚分布变化的影响。"
        "本章保留共焦壳解析模型，分别改变外场方向、材料参数和几何比例，考察不同条件下曲线的变化。"
        "图\u00a07、图\u00a08 为解析计算结果。"
    )
    if p.runs[0].text != new_text:
        p.runs[0].text = new_text
        changes.append("第 5 章开头覆盖第 4.4 节内容")

    # Table 6 definitions: average uniformity, sample range, kappa baseline and A.
    p = find_paragraph(doc, "将均匀外场换成矩形线圈产生的非均匀场")
    if replace_run_exact(
        p,
        "。表\u00a06 中 κ 表示线圈尺寸与基准尺寸之比。",
        "。平均均匀度取艇体外表面 41 个轴向位置、每个位置 16 个周向点（共 656 点）的平均相对偏差，按 1 − mean(|Bcoil − B0| / |B0|) 计算。表\u00a06 中 κ = Lx / 100\u00a0m，Lx 为纵向线圈跨度。",
    ):
        changes.append("表 6 补充平均均匀度、取样范围、κ 与 A 的定义")

    p = find_paragraph(doc, "表 6　模拟背景场的平均均匀度与感应场计算精度")
    new_caption = "表 6　模拟背景场的平均均匀度与感应场计算精度（A = 100% − ε2）"
    if p.runs[0].text != new_caption:
        p.runs[0].text = new_caption
        changes.append("表 6 标题补充 A 的定义")

    p = find_paragraph(doc, "王锴松等[3]报告")
    if replace_run_exact(
        p,
        "报告，整体均匀度达到 91% 时，感应场测量精度超过 90%。表\u00a06 中，平均均匀度从 88.86% 升至 93.78% 时，计算精度由 89.44% 升至 92.57%。两组数据的变化趋势一致。本文模型与文献不同，整体均匀度与平均均匀度的统计口径也未确认一致，且本文未在 91% 处采样，因而只能作趋势比较。",
        "报告，整体均匀度达到 91% 时，单一垂向分量 Z_i,z 的测量精度超过 90%。表\u00a06 中，平均均匀度从 88.86% 升至 93.78% 时，本文按三分量定义的计算精度由 89.44% 升至 92.57%。两组数据趋势一致，但统计区域、权重和精度定义尚未对齐，本文也未在 91% 处采样，因而只能作趋势比较。",
    ):
        changes.append("第 5.4 节明确文献 91% 对应单一垂向分量")

    p = find_paragraph_by_prefix_and_contains(doc, "王锴松等", "图 8")
    concise_comparison = (
        "王锴松等[3]图 8 的整体/主船体均匀度、91% 时单一分量 Z_i,z 的精度，与本文平均均匀度和三分量 A 的统计口径不同。"
        "本文在 88.86% 和 93.78% 两个计算点的精度为 89.44% 和 92.57%，没有 91% 同条件采样，"
        "因此只能说明趋势一致，尚不能完成同条件的定量复现。"
    )
    if replace_paragraph_with_text(p, concise_comparison):
        changes.append("第 5.5 节缩写并补全文献图表、轴定义、数值与不可比原因")

    p = find_paragraph(doc, "（4）八组线圈算例中")
    if replace_run_exact(
        p,
        "所述的变化趋势，具体数值仅适用于本文算例。",
        "所述的变化趋势，具体数值仅适用于本文算例；尚未验证文献 91% 条件下的定量复现。",
    ):
        changes.append("结论第(4)条保留趋势结论并披露定量复现风险")

    doc.save(DOCX)
    print(f"updated: {DOCX}")
    if changes:
        for item in changes:
            print(f"- {item}")
    else:
        print("- already up to date")


if __name__ == "__main__":
    main()
