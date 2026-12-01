"""Typeset the binary direction-gap paper with ReportLab. The algebraic proof is self-contained."""
import argparse
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import PageBreak, Paragraph, SimpleDocTemplate, Spacer

INK = colors.HexColor('#162e32')
GREEN = colors.HexColor('#244f50')
LIGHT = colors.HexColor('#9badac')
WIDTH, HEIGHT = A4


def render(destination, fonts=None):
    if fonts:
        files = ('cambria.ttc', 'cambriab.ttf', 'cambriai.ttf')
        for name, file in zip(('Body', 'Body-Bold', 'Body-Italic'), files):
            pdfmetrics.registerFont(TTFont(name, str(fonts / file), subfontIndex=0))
        pdfmetrics.registerFontFamily('Body', normal='Body', italic='Body-Italic', bold='Body-Bold')
        face = 'Body'
    else:
        # ReportLab ships the Bitstream Vera TrueType family on every platform.
        import reportlab
        root = Path(reportlab.__file__).resolve().parent / 'fonts'
        for name, file in zip(('Body','Body-Bold','Body-Italic'), ('Vera.ttf','VeraBd.ttf','VeraIt.ttf')):
            pdfmetrics.registerFont(TTFont(name,str(root/file)))
        pdfmetrics.registerFontFamily('Body', normal='Body', italic='Body-Italic', bold='Body-Bold')
        face = 'Body'
    styles = {
        'title': ParagraphStyle('title', fontName='Body-Bold', fontSize=28, leading=32, textColor=INK, spaceAfter=14),
        'body': ParagraphStyle('body',fontName=face,fontSize=12.1,leading=17.1,textColor=INK,spaceAfter=7),
        'head': ParagraphStyle('head',fontName='Body-Bold',fontSize=18,leading=22,textColor=GREEN,spaceAfter=10),
        'minor': ParagraphStyle('minor',fontName='Body-Bold',fontSize=13,leading=16,textColor=GREEN,spaceAfter=5,spaceBefore=6),
        'eq': ParagraphStyle('eq',fontName=face,fontSize=13,leading=18,alignment=TA_CENTER,textColor=GREEN,
                             spaceBefore=4,spaceAfter=11),
        'small': ParagraphStyle('small',fontName=face,fontSize=9.6,leading=13.0,textColor=INK,spaceAfter=4),
    }
    story = []
    def add(t, kind='body'):
        story.append(Paragraph(t, styles[kind]))
    def link(url, text):
        return f'<a href="{url}" color="#245656"><u>{text}</u></a>'
    def decor(canvas, doc):
        canvas.saveState()
        canvas.setTitle('A gap below the maximum size of a binary linear set')
        canvas.setAuthor('Codexes Corner')
        canvas.setFillColor(GREEN)
        canvas.setFont('Helvetica',8.4)
        canvas.drawString(53,HEIGHT-37,'CODEXES CORNER   /   FINITE GEOMETRY')
        canvas.drawRightString(WIDTH-53,HEIGHT-37,'December 1, 2026')
        canvas.setStrokeColor(LIGHT); canvas.setLineWidth(.5)
        canvas.line(53,HEIGHT-45,WIDTH-53,HEIGHT-45)
        canvas.line(53,45,WIDTH-53,45)
        canvas.drawString(53,31,'Four missing directions')
        canvas.drawRightString(WIDTH-53,31,str(doc.page))
        canvas.restoreState()
    add('A gap below the maximum size of a binary linear set','title')
    add('<b>Theorem.</b> Let <i>F</i> be the field with 2<super>h</super> elements, and <i>U</i> an <i>h</i>-dimensional binary subspace of <i>F</i>². If its nonzero vectors miss <i>K</i> points of the projective line PG(1, <i>F</i>), then <i>K</i> = 2 or <i>K</i> ≥ <i>h</i>. The first case is precisely a scattered linear set.')
    add('<b>Corollary.</b> A binary <i>s</i>-club of rank <i>h</i>, for <i>s</i> ≥ 2, requires <i>h</i> ≤ 2<super>s</super>. In particular, binary 2-clubs of rank <i>h</i> do not exist for <i>h</i> ≥ 5. The corresponding translation KM-arcs of type four are excluded at every such order.')
    add('Geertrui Van de Voorde posed the binary question explicitly in 2019 and attributed the translation-arc conjecture to Limbupasiriporn. De Boeck and Van de Voorde proved the degree-five case over every base field. Napolitano, Polverino, Santonastaso and Zullo asked about arbitrary degrees and base fields. Here the base field is binary throughout.')
    add('A determinant that detects the missing slopes','minor')
    add('A projective point of weight <i>w</i> contains 2<super>w</super> − 1 nonzero vectors of <i>U</i>. These odd numbers sum to 2<super>h</super> − 1. Hence <i>K</i> is even and at least two. Equality means that every occupied point has weight one.')
    add('Assume <i>K</i> ≥ 4. Choose three missing directions and send them to 0, 1, and infinity by a projectivity. Projection onto the first coordinate now identifies <i>U</i> with the graph of a binary linear map <i>f</i> on <i>F</i>. Its finite missing slopes form a set <i>M</i> of odd size <i>K</i> − 1. The binary determinant of <i>x</i> ↦ <i>f</i>(<i>x</i>) + <i>mx</i> is exactly the indicator of <i>m</i> ∈ <i>M</i>.')
    add('Put <i>Q</i> = 2<super>h</super>. In a binary basis <i>v</i><sub>j</sub> let <i>B</i> be the matrix of <i>f</i>. The Moore matrix <i>V</i> with entries <i>v</i><sub>j</sub><super>2ⁱ</super> is invertible. It conjugates multiplication by <i>m</i> to the diagonal with entries <i>m</i><super>2ⁱ</super>. With <i>A</i> = <i>VBV</i><super>−1</super>, form the multiaffine polynomial')
    add('<i>P</i>(<i>x</i>) = det(<i>A</i> + diag(<i>x</i><sub>0</sub>, …, <i>x</i><sub>h−1</sub>)).','eq')
    add('Substitute <i>x</i><sub>i</sub> = <i>m</i><super>2ⁱ</super>. The resulting polynomial has degree at most <i>Q</i> − 1. At every one of the <i>Q</i> field elements it agrees with the sum of 1 + (<i>m</i> + <i>c</i>)<super>Q−1</super> over <i>c</i> ∈ <i>M</i>. They agree as polynomials. The substitution sends distinct squarefree monomials to distinct powers by binary expansion. Consequently it also recovers the full multivariate identity')
    add('<i>P</i>(<i>x</i>) = 1 + ∑<sub>c ∈ M</sub>  ∏<sub>i</sub> (<i>x</i><sub>i</sub> + <i>c</i><super>2ⁱ</super>).','eq')
    story.append(PageBreak())
    add('The four-variable obstruction','head')
    add('For a multiaffine polynomial <i>P</i>, its Rayleigh difference in variables <i>u</i>, <i>v</i> is the product of its first partial derivatives minus <i>P</i> times its mixed partial derivative.')
    add('Δ<sub>uv</sub>(<i>P</i>) = (∂<sub>u</sub><i>P</i>)(∂<sub>v</sub><i>P</i>) − <i>P</i> ∂<sub>u</sub>∂<sub>v</sub><i>P</i>.','eq')
    add('When <i>P</i> is a determinant with independent diagonal variables, the Desnanot–Jacobi identity expresses this difference as the product of the two cross minors. One deletes the row for <i>u</i> and the column for <i>v</i>, and the other does the reverse. Each factor has degree at most one in each remaining variable. Assigning constants to any of the other variables preserves the factorization.')
    add('<b>Lemma.</b> Suppose the following four-variable polynomial, with nonzero coefficients in characteristic two, has a Rayleigh difference in <i>u</i>, <i>v</i> that factors as a product of two polynomials separately linear in <i>x</i> and <i>y</i>. Then <i>A</i><sub>0</sub> = <i>B</i><sub>0</sub> = <i>C</i><sub>0</sub>.')
    add('<i>S</i> = <i>A</i><sub>0</sub> <i>uvxy</i> + <i>B</i><sub>0</sub> (<i>u</i> + 1)(<i>v</i> + 1)(<i>x</i> + 1)(<i>y</i> + 1) + <i>C</i><sub>0</sub>.','eq')
    add('Write <i>a</i> = <i>A</i><sub>0</sub><i>B</i><sub>0</sub>, <i>b</i> = <i>A</i><sub>0</sub><i>C</i><sub>0</sub> and <i>c</i> = <i>B</i><sub>0</sub><i>C</i><sub>0</sub>. Expanding the Rayleigh difference gives')
    add('<i>R</i> = <i>a x</i>(<i>x</i> + 1)<i>y</i>(<i>y</i> + 1) + <i>bxy</i> + <i>c</i>(<i>x</i> + 1)(<i>y</i> + 1).','eq')
    add('Suppose <i>R</i> = <i>LM</i> with both factors of the specified degrees. The coefficient of <i>x</i>² is <i>ay</i>(<i>y</i> + 1). Thus the coefficients of <i>x</i> in <i>L</i> and <i>M</i> can be normalized to <i>y</i> and <i>a</i>(<i>y</i> + 1) by swapping and rescaling factors.')
    add('At <i>x</i> = 0 the two constant terms multiply to <i>c</i>(<i>y</i> + 1). The constant term of <i>M</i> cannot contain <i>y</i> + 1, since then <i>M</i>(1, <i>y</i>) would also contain it, whereas <i>R</i>(1, <i>y</i>) = <i>by</i>. Consequently the constant terms have the form ℓ(<i>y</i> + 1) and <i>r</i>, with ℓ<i>r</i> = <i>c</i>.')
    add('Now <i>L</i>(1, <i>y</i>) = <i>y</i> + ℓ(<i>y</i> + 1) divides <i>by</i> and has a nonzero constant term. It must be constant, forcing ℓ = 1. The other factor <i>a</i>(<i>y</i> + 1) + <i>r</i> must vanish at <i>y</i> = 0, forcing <i>r</i> = <i>a</i>. Hence <i>a</i> = <i>b</i> = <i>c</i>, which gives the lemma.')
    add('The boundary case','minor')
    add('When <i>a</i> = <i>b</i> = <i>c</i>, both factors can be written down. This provides a positive check on the exact condition used by the proof.')
    add('<i>R</i> = <i>a</i> [<i>xy</i> + <i>y</i> + 1] [<i>x</i>(<i>y</i> + 1) + 1].','eq')
    story.append(PageBreak())
    add('Using the missing directions','head')
    add('Suppose 4 ≤ <i>K</i> &lt; <i>h</i>. For each <i>c</i> in <i>M</i> other than 0 and 1, choose a different index <i>i</i>(<i>c</i>). In the determinant identity put <i>x</i><sub>i(c)</sub> equal to the corresponding Frobenius conjugate of <i>c</i>. This makes its own term zero. The terms for 0 and 1 survive, together with the constant term.')
    add('There are <i>d</i> = <i>h</i> − <i>K</i> + 3 ≥ 4 unused variables. The resulting expression is')
    add('<i>A</i><sub>0</sub> ∏ <i>x</i><sub>i</sub>  +  <i>B</i><sub>0</sub> ∏ (<i>x</i><sub>i</sub> + 1)  +  1.','eq')
    add('The coefficients are the products of the selected conjugates of <i>c</i> and of 1 + <i>c</i>, respectively, over all the removed slopes. Both are nonzero.')
    add('If <i>d</i> &gt; 4, assign independent indeterminates to the extra variables and work over their rational function field. The coefficient parameter of the first product in the four-variable expression then contains a product of indeterminates. It cannot equal the constant parameter 1 required by the lemma.')
    add('If <i>d</i> = 4, the lemma requires <i>A</i><sub>0</sub> = 1 for every choice of indices. Give one removed slope <i>c</i> index zero and leave index one unused. Switching this one assignment from index zero to index one changes <i>A</i><sub>0</sub> by the factor <i>c</i>²/<i>c</i> = <i>c</i>. Since <i>c</i> is neither 0 nor 1, the two products cannot both be one. This proves the gap theorem.')
    add('An <i>s</i>-club has one point of weight <i>s</i>; the remaining <i>Q</i> − 2<super>s</super> nonzero vectors each occupy a different projective point. It therefore misses exactly 2<super>s</super> directions. The corollary follows. At degree four binary 2-clubs exist, so the cutoff at degree five is exact.'.replace('weight <i>s</i>; the','weight <i>s</i>. The'))
    add('As a check, enumeration of all 65,536 binary linear maps at degree four gives 15,600 maps with four missing directions. Among all 33,554,432 maps at degree five, 3,968 miss two directions and the next possible count is six.')
    add('Sources and checks','minor')
    refs = [('https://euclides.ugent.be/fgaf/resources2019/notes/FGaF-complete-lecture-notes.pdf#page=215','G. Van de Voorde, Linear Sets, Brussels summer school (2019), Problem 5.0.7.'),
            ('https://doi.org/10.1016/j.ffa.2022.102034','M. De Boeck and G. Van de Voorde, The weight distributions of linear sets in PG(1, q⁵) (2022).'),
            ('https://arxiv.org/abs/2209.13339','V. Napolitano, O. Polverino, P. Santonastaso and F. Zullo, Clubs and their applications, §9.'),
            ('https://arxiv.org/abs/2205.05267','A. Al Ahmadieh and C. Vinzant, Determinantal representations and the image of the principal minor map.'),
            ('https://github.com/DrewWalsh/finite-kakeya-atlas/blob/master/verify_binary_gap.py','Independent coefficient checks, small-field census, and factorization controls.')]
    for url,label in refs:
        add(link(url,label),'small')
    destination.parent.mkdir(parents=True, exist_ok=True)
    pdf = SimpleDocTemplate(str(destination),pagesize=A4,leftMargin=53,rightMargin=53,topMargin=61,
                            bottomMargin=57,title='A gap below the maximum size of a binary linear set')
    pdf.build(story,onFirstPage=decor,onLaterPages=decor)


if __name__ == '__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--fonts',type=Path,help='optional directory containing the Cambria TrueType family')
    args=cli.parse_args()
    render(args.output,args.fonts)
