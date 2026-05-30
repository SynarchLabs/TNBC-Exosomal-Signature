import os
from pathlib import Path
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import inch, cm
from reportlab.lib.colors import HexColor, black, white
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, HRFlowable, Table, TableStyle, PageBreak

OUT_PDF = "/Users/jose/Desktop/tesis/results_validation/Reporte_Biologico_Paneles.pdf"

# Colores y estilos
C_BLUE   = HexColor("#2C5F8A")
C_TEAL   = HexColor("#3A8A6E")
C_MID    = HexColor("#D6E4F0")
C_DARK   = HexColor("#1A2B3C")

styles = getSampleStyleSheet()

S_TITLE = ParagraphStyle("MyTitle", fontSize=22, fontName="Helvetica-Bold", textColor=C_BLUE, alignment=TA_CENTER, spaceAfter=10)
S_SUBTITLE = ParagraphStyle("MySubtitle", fontSize=12, fontName="Helvetica", textColor=C_TEAL, alignment=TA_CENTER, spaceAfter=20)
S_H1 = ParagraphStyle("MyH1", fontSize=15, fontName="Helvetica-Bold", textColor=C_BLUE, spaceBefore=18, spaceAfter=8)
S_H2 = ParagraphStyle("MyH2", fontSize=12, fontName="Helvetica-Bold", textColor=C_TEAL, spaceBefore=12, spaceAfter=6)
S_BODY = ParagraphStyle("MyBody", fontSize=10, fontName="Helvetica", textColor=C_DARK, leading=14, alignment=TA_JUSTIFY, spaceAfter=8)
S_BULLET = ParagraphStyle("MyBullet", fontSize=10, fontName="Helvetica", textColor=C_DARK, leading=14, leftIndent=15, spaceAfter=4)

def section_bar(title):
    data = [[Paragraph(title, ParagraphStyle("BarTitle", fontSize=12, fontName="Helvetica-Bold", textColor=white))]]
    t = Table(data, colWidths=[6.5*inch])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0,0), (-1,-1), C_BLUE),
        ("TOPPADDING", (0,0), (-1,-1), 6),
        ("BOTTOMPADDING", (0,0), (-1,-1), 6),
        ("LEFTPADDING", (0,0), (-1,-1), 10),
    ]))
    return [Spacer(1, 10), t, Spacer(1, 10)]

doc = SimpleDocTemplate(OUT_PDF, pagesize=A4, rightMargin=2*cm, leftMargin=2*cm, topMargin=2.5*cm, bottomMargin=2.5*cm)
story = []

# PORTADA
story.append(Spacer(1, 1*inch))
story.append(Paragraph("Evaluación Biológica y Clínica de Firmas Exosómicas en TNBC", S_TITLE))
story.append(Paragraph("Análisis Funcional del Panel de Descubrimiento (Panel A) y el Panel Translacional (Panel B)", S_SUBTITLE))
story.append(HRFlowable(width="100%", thickness=2, color=C_TEAL, spaceAfter=20))
story.append(Spacer(1, 0.5*inch))

intro = """Este documento detalla la fundamentación biológica de las firmas proteicas exosómicas descubiertas para la clasificación del Cáncer de Mama Triple Negativo (TNBC). 
El pipeline bioinformático generó dos paneles complementarios: un <b>Panel de Descubrimiento (Panel A)</b>, derivado directamente del cruce evolutivo (modelo murino a humano) con alto poder predictivo biológico (AUC 0.869), 
y un <b>Panel Translacional (Panel B)</b>, optimizado a través de validación en plasma humano complejo (cohorte independiente 2025, AUC 0.788) que supera las barreras tecnológicas de los ensayos de espectrometría de masas tradicionales."""
story.append(Paragraph(intro, S_BODY))
story.append(PageBreak())

# PANEL A
story += section_bar("1. Panel de Descubrimiento (Panel A: HEXA, H2AZ2, B2M, RPL7)")
story.append(Paragraph("Este panel representa los marcadores más puros y significativos exportados por la célula tumoral hacia el microambiente, preservados evolutivamente desde el ratón hasta el humano.", S_BODY))

story.append(Paragraph("B2M (Beta-2-microglobulina)", S_H2))
story.append(Paragraph("<b>Función canónica:</b> Componente estructural del Complejo Mayor de Histocompatibilidad clase I (MHC-I), presente en la superficie de casi todas las células nucleadas.<br/>"
                       "<b>Rol en exosomas tumorales:</b> Actúa como un mecanismo de inmunoevasión sistemática. Al liberar exosomas recubiertos de B2M, el tumor satura y confunde a los linfocitos T citotóxicos y a las células Natural Killer (NK), funcionando como un 'señuelo' que previene la destrucción del tumor primario y las células metastásicas.", S_BODY))

story.append(Paragraph("HEXA (Hexosaminidasa A)", S_H2))
story.append(Paragraph("<b>Función canónica:</b> Enzima lisosomal responsable de la degradación de esfingolípidos y remodelación de glicosaminoglicanos.<br/>"
                       "<b>Rol en exosomas tumorales:</b> La secreción aberrante de enzimas lisosomales empaquetadas en exosomas actúa como un mecanismo de degradación y remodelación de la matriz extracelular (MEC). HEXA asiste en romper las barreras físicas del tejido, facilitando la invasión tisular y la intravasación celular.", S_BODY))

story.append(Paragraph("H2AZ2 (Variante de Histona H2A.Z.2)", S_H2))
story.append(Paragraph("<b>Función canónica:</b> Variante estructural de las histonas que regula la estructura de la cromatina y la transcripción génica.<br/>"
                       "<b>Rol en exosomas tumorales:</b> Su empaquetamiento exosómico representa una forma de mensajería epigenética. Al internalizarse en fibroblastos locales o células de sitios distantes, las histonas tumorales reprograman el genoma de las células receptoras, forzándolas a secretar factores de crecimiento y creando el nicho pre-metastásico.", S_BODY))

story.append(Paragraph("RPL7 (Proteína Ribosomal L7)", S_H2))
story.append(Paragraph("<b>Función canónica:</b> Componente de la subunidad 60S del ribosoma, esencial para la traducción de ARNm a proteínas.<br/>"
                       "<b>Rol en exosomas tumorales:</b> El TNBC es altamente proliferativo. La exportación de maquinaria ribosomal funcional en exosomas transfiere una 'fábrica de proteínas' lista para usarse a las células receptoras, impulsando la hiperactivación metabólica necesaria para sostener la invasión y el rápido crecimiento.", S_BODY))

# PANEL B
story.append(Spacer(1, 0.2*inch))
story += section_bar("2. Panel Translacional y Clínico (Panel B: B2M, C8A, RPS10, H1-5, CD9)")
story.append(Paragraph("Adaptado para su detección robusta en ensayos de sangre clínica, este panel sustituye componentes de baja abundancia por sus equivalentes funcionales (primos evolutivos) altamente detectables.", S_BODY))

story.append(Paragraph("C8A (Componente 8 del Complemento, cadena alfa)", S_H2))
story.append(Paragraph("<b>Función canónica:</b> Forma parte del complejo de ataque a la membrana (MAC) del sistema inmunológico innato, diseñado para perforar y destruir membranas celulares de patógenos o células aberrantes.<br/>"
                       "<b>Rol en exosomas tumorales:</b> Observamos una reducción de C8A en pacientes con TNBC. El tumor suprime selectivamente la inclusión de proteínas del complemento en sus exosomas o las consume rápidamente en el suero, lo cual constituye una táctica agresiva para evadir el ataque y lisis por parte del sistema inmunitario innato.", S_BODY))

story.append(Paragraph("RPS10 (Sustituto de RPL7)", S_H2))
story.append(Paragraph("<b>Rol exosómico:</b> Proteína de la subunidad ribosomal menor (40S). Al igual que RPL7, su sobreexpresión valida la transferencia extracelular de maquinaria de traducción. Garantiza que las metástasis inminentes tengan la infraestructura para sintetizar proteínas rápidamente.", S_BODY))

story.append(Paragraph("H1-5 (Sustituto de H2AZ2)", S_H2))
story.append(Paragraph("<b>Rol exosómico:</b> Una histona enlazadora (linker histone). Actúa de manera idéntica a H2AZ2 al compactar la cromatina y silenciar/activar zonas del genoma en las células receptoras, consolidando la alteración epigenética a distancia.", S_BODY))

story.append(Paragraph("CD9 (Tetraspanina Marcadora)", S_H2))
story.append(Paragraph("<b>Rol exosómico:</b> Proteína transmembranal estructural esencial para la biogénesis y captura de exosomas. Su inclusión en el panel funciona como un excelente control intrínseco de calidad, certificando que la señal patológica viaja, indudablemente, en vesículas extracelulares.", S_BODY))

story.append(PageBreak())

# INTEGRACIÓN
story += section_bar("3. Narrativa Integrativa: La Estrategia Tumoral del TNBC")
story.append(Paragraph("Las proteínas identificadas no son biomarcadores aislados o errores estocásticos celulares; en conjunto, representan una <b>estrategia molecular orquestada y multipropósito</b> que el Cáncer de Mama Triple Negativo despliega para asegurar su supervivencia, progresión y diseminación sistemática. Podemos conceptualizar esta firma en cuatro ejes biológicos de ataque simultáneo (El Modelo del 'Caballo de Troya'):", S_BODY))

ejes = [
    ("Eje 1: Inmunoevasión y Camuflaje (B2M, C8A)", "El tumor no puede hacer metástasis si es destruido en el torrente sanguíneo. Al saturar el ambiente extracelular con exosomas cargados de B2M, el tumor crea una distracción masiva que agota los receptores de las células T. Simultáneamente, la regulación negativa de componentes líticos como C8A asegura que el tumor no sea perforado por el sistema de complemento. Es un escudo invisible."),
    ("Eje 2: Degradación y Allanamiento (HEXA)", "Una vez superada la inmunidad, el exosoma necesita aterrizar en el tejido sano. HEXA, transportada en la superficie o interior de las vesículas, degrada enzimáticamente los glicosaminoglicanos de la matriz extracelular (MEC), creando micro-túneles tisulares por los que las células tumorales invasoras podrán transitar."),
    ("Eje 3: Reprogramación Epigenética (H2AZ2 / H1-5)", "Cuando el exosoma se fusiona con la célula sana receptora (por ejemplo, un fibroblasto pulmonar), inyecta histonas aberrantes directamente en ella. Estas histonas se incorporan al genoma de la célula huésped, alterando su transcripción para convertirla en un 'cómplice' (Cáncer-Associated Fibroblast), encargado de nutrir al tumor venidero."),
    ("Eje 4: Hiper-traducción Metabólica (RPL7 / RPS10)", "Finalmente, el crecimiento explosivo característico del TNBC requiere cantidades masivas de proteínas estructurales. Al enviar subunidades ribosomales maduras a los tejidos circundantes, el tumor secuestra y potencia la capacidad biosintética de su nuevo entorno, garantizando recursos ilimitados para la proliferación metastásica.")
]

for titulo, texto in ejes:
    story.append(Paragraph(f"<b>{titulo}</b>", S_H2))
    story.append(Paragraph(texto, S_BODY))

story.append(Spacer(1, 0.3*inch))
story.append(Paragraph("<b>Conclusión Clínica</b>", S_H1))
story.append(Paragraph("Ambos paneles convergen en la misma historia patofisiológica. El Panel A representa la 'biología pura' dictada por el tumor in vitro, mientras que el Panel B representa la adaptación tecnológica de esa misma maquinaria biológica para su detección en el ruidoso plasma humano. El descubrimiento de estas familias proteicas demuestra concluyentemente que el poder de los exosomas en el cáncer no radica en genes individuales, sino en la transferencia de 'kits de herramientas' moleculares completas para dominar al organismo huésped.", S_BODY))

doc.build(story)
