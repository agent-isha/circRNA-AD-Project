"""One-page PDF result report (reportlab)."""

from __future__ import annotations

import io
from datetime import datetime, timezone

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

from app.constants import DISCLAIMER

INK, MUTED, LINE = colors.HexColor("#14213D"), colors.HexColor("#5B6475"), colors.HexColor("#D9DEE6")


def build_pdf(result: dict, card: dict) -> bytes:
    buf = io.BytesIO()
    doc = SimpleDocTemplate(buf, pagesize=A4, leftMargin=16 * mm, rightMargin=16 * mm, topMargin=14 * mm,
                            bottomMargin=14 * mm, title="circRNA-AD Predictor report")
    ss = getSampleStyleSheet()
    h1 = ParagraphStyle("h1", parent=ss["Title"], fontSize=18, textColor=INK, alignment=0, spaceAfter=2)
    h2 = ParagraphStyle("h2", parent=ss["Heading2"], fontSize=11.5, textColor=INK, spaceBefore=8, spaceAfter=4)
    body = ParagraphStyle("body", parent=ss["BodyText"], fontSize=9, leading=12, textColor=INK)
    small = ParagraphStyle("small", parent=body, fontSize=8, leading=10.5, textColor=MUTED)
    warn = ParagraphStyle("warn", parent=body, backColor=colors.HexColor("#FFF4E5"), borderPadding=6,
                          borderColor=colors.HexColor("#C2571A"), borderWidth=0.6)

    def table(rows, widths, header=True):
        t = Table(rows, colWidths=widths, hAlign="LEFT")
        style = [("FONTSIZE", (0, 0), (-1, -1), 8.5), ("TEXTCOLOR", (0, 0), (-1, -1), INK),
                 ("LINEBELOW", (0, 0), (-1, -1), 0.4, LINE), ("VALIGN", (0, 0), (-1, -1), "TOP"),
                 ("TOPPADDING", (0, 0), (-1, -1), 3), ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]
        if header:
            style += [("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"), ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#E9EDF2"))]
        t.setStyle(TableStyle(style))
        return t

    perf = card["cv_performance"]
    story = [Paragraph("circRNA-AD Predictor: result report", h1),
             Paragraph(f"Generated {datetime.now(timezone.utc):%Y-%m-%d %H:%M} UTC · Sample <b>{result['sample_id']}</b>", small),
             Spacer(1, 6), Paragraph(DISCLAIMER, warn), Paragraph("Result", h2)]
    story.append(table([
        ["Estimated AD-class probability", f"{result['probability']:.3f}"],
        ["Model output at the pre-specified 0.5 threshold", result["classification"]],
        ["Declared cell type", result["cell_type"]], ["Input unit", result["unit"]], ["Total mapped reads", f"{int(result['total_mapped_reads']):,}"],
        ["Model circRNAs detected", f"{result['n_detected']} of {len(card['features'])}"],
    ], [95 * mm, 80 * mm], header=False))

    story.append(Paragraph("Input validation", h2))
    issues = result["issues"] or [{"level": "ok", "message": "All checks passed."}]
    story.append(table([["Level", "Message"]] + [[i["level"], Paragraph(i["message"], body)] for i in issues],
                       [22 * mm, 153 * mm]))

    story.append(Paragraph("Top contributing circRNAs", h2))
    rows = [["circRNA (hg19)", "Host gene", "Reads", "log2 RPM", "Weight", "Contribution"]]
    for c in result["top_contributions"][:15]:
        rows.append([c["feature_id"], c["host_gene"], f"{c['read_count']:g}", f"{c['log2_value']:.2f}",
                     f"{c['weight']:+.3f}", f"{c['contribution']:+.3f}"])
    story.append(table(rows, [52 * mm, 24 * mm, 17 * mm, 22 * mm, 22 * mm, 26 * mm]))
    story.append(Paragraph("Contribution = weight × standardised log2 value (log-odds). Positive values push towards the "
                           "AD class, negative towards control. They describe the model, not biological causation.", small))

    story.append(Paragraph("About the model", h2))
    story.append(Paragraph(
        f"{card['model_name']} trained on {card['trained_on']}. Nested cross-validation (5×5-fold): ROC-AUC "
        f"{perf['ROC_AUC_mean']:.2f} (95% CI {card['cv_auc_ci95'][0]:.2f}-{card['cv_auc_ci95'][1]:.2f}), balanced accuracy "
        f"{perf['Balanced_accuracy_mean']:.2f}, sensitivity {perf['Sensitivity_mean']:.2f}, specificity "
        f"{perf['Specificity_mean']:.2f}. Threshold: {card['threshold_justification']} Not tested on independent data; "
        f"probabilities are not calibrated. Model file sha256 {card['model_sha256'][:16]}…", body))
    doc.build(story)
    return buf.getvalue()
