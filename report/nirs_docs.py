"""Generate local, unsigned AITU forms using the compiled competition report."""

import re
from pathlib import Path

import pymupdf
from docx import Document
from docx.shared import Mm, Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH

base = Path(__file__).resolve().parent
out = base.parent / "nirs_submission"
out.mkdir(exist_ok=True)


def macros(name):
    return dict(
        re.findall(
            r"\\newcommand\{\\(\w+)\}\{([^{}]*)\}",
            (base / name).read_text(encoding="utf8"),
        )
    )


m = macros("nirs_meta.tex")
r = macros("results_macros.tex")
title = m["WorkTitle"]
name = m["AuthorName"]
supervisor = m["SupervisorName"]
with pymupdf.open(base / "nirs_report.pdf") as pdf:
    pages = len(pdf)
    texts = [p.get_text() for p in pdf]
    text = "\n".join(texts)
assert (
    20 <= pages <= 40
    and "Введение" in texts[2]
    and "??" not in text
    and "—" not in text
)


def count(pattern):
    seq = [int(i) for i in re.findall(pattern, text, re.M)]
    assert seq and seq == list(range(1, len(seq) + 1))
    return len(seq)


tables = count(r"^Таблица (\d+)\.")
figs = count(r"^Рис\. (\d+)\.")
refs = count(r"^\[(\d+)\] ")
app = [i for i, s in enumerate(texts) if s.startswith("Приложение ")]
print(pages, tables, figs, refs, len(app), pages - app[0])


def create(heading):
    global doc
    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Mm(210)
    sec.page_height = Mm(297)
    sec.left_margin = Mm(25)
    sec.right_margin = Mm(20)
    sec.top_margin = sec.bottom_margin = Mm(22)
    style = doc.styles["Normal"]
    style.font.name = "Times New Roman"
    style.font.size = Pt(12)
    style.paragraph_format.line_spacing = 1
    style.paragraph_format.space_after = Pt(6)
    doc.core_properties.author = ""
    doc.core_properties.title = heading
    para(heading, True, True)


def para(s, bold=False, center=False):
    assert "—" not in s
    p = doc.add_paragraph()
    if center:
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run(s).bold = bold


def line(label, value):
    p = doc.add_paragraph()
    p.add_run(label + "  ").bold = True
    p.add_run(str(value))


def save(filename):
    doc.save(out / (filename + ".docx"))


create("АННОТАЦИЯ НАУЧНОЙ РАБОТЫ")
para("на конкурс научно-исследовательских работ студентов", center=True)
for i, (key, value) in enumerate(
    [
        ("Название", title),
        ("ГРНТИ", m["Grnti"]),
        ("Вуз", m["University"]),
        ("Год завершения", m["FinalYear"]),
        ("Объём работы", f"{pages} стр."),
        ("Приложения", f"{len(app)} (объём {pages - app[0]} стр.)"),
        ("Иллюстрации", figs),
        ("Таблицы", tables),
        ("Источники литературы", refs),
    ],
    1,
):
    line(f"{i}. {key}", value)
para("Характеристика работы", True, True)
line(
    "Цель.",
    "Оценить устойчивость вывода о взаимодействии BYL719 и LJM716 на данных пациентских ксенографтов при изменении модели роста, экспозиции и структуры ошибок.",
)
line(
    "Задачи.",
    "Проверить отбор линий, сопоставить законы роста, изучить чувствительность к экспозиции, проверить перенос прогноза, сравнить индексы ответа и оценить калибровку тестов.",
)
line(
    "Методы.",
    "Двухпопуляционные дифференциальные уравнения, нелинейная регрессия, профиль правдоподобия, блочный бутстрэп, исключение линий, перекрёстная проверка, индексы HSA и Bliss, mRECIST и имитационный эксперимент.",
)
line(
    "Основные результаты.",
    f"При относительной экспозиции {r['Alpha']} оценка взаимодействия в основной когорте составила {r['PrimaryPsi']}. Бутстрэп-интервал включает ноль. Исключение X-3873 меняет знак оценки. Из {r['PrecisionN']} нулевых имитаций тест с фиксированным масштабом отклонил гипотезу в {r['RejectFixed']} случаях, с оценённым масштабом в {r['RejectMLE']}. Устойчивое превышение независимого эффекта не подтверждено.",
)
line("Документы об использовании результатов", "Да / Нет (уточнить)")
para(f"Автор  ____________  {name}                              Дата  ______________")
save("01_annotation")

create("СВЕДЕНИЯ ОБ АВТОРЕ И НАУЧНОМ РУКОВОДИТЕЛЕ")
para("работы, представленной на конкурс НИРС", center=True)
para(title, True, True)
para("Автор", True)
for label, value in [
    ("ФИО", name),
    ("Вуз", m["University"]),
    ("Группа", m["StudyGroup"]),
    ("Курс", "________"),
    ("Образовательная программа", m["ProgrammeCode"] + " " + m["Programme"]),
    ("Телефон", "_______________________"),
    ("Электронная почта", "_____________________________"),
    ("Домашний адрес", "____________________________________________"),
]:
    line(label, value)
para("Научный руководитель", True)
for label, key in [
    ("ФИО", "SupervisorName"),
    ("Учёная степень", "SupervisorDegree"),
    ("Должность", "SupervisorPosition"),
]:
    line(label, m[key])
line("Организация", "______________________________________________")
line("Телефон и электронная почта", "________________________________")
para("")
para("Проректор по науке и инновациям " + m["ViceRector"])
para("")
para("Научный руководитель     ______________     " + supervisor)
para("Автор работы                     ______________     " + name)
para("Дата  ___________________")
save("02_author_supervisor")

create("ОТЗЫВ НАУЧНОГО РУКОВОДИТЕЛЯ")
para("о степени самостоятельности выполнения научной работы", center=True)
para("Проект для проверки и заполнения научным руководителем", True, True)
para(title, True, True)
line("Автор", name + ", " + m["StudyGroup"] + ", " + m["Programme"])
para(
    "Работа посвящена устойчивости вывода об эффекте комбинации препаратов. В ней сопоставлены модели роста опухолей, выполнена проверка на отложенных наблюдениях и рассмотрены ограничения статистического вывода при повторных измерениях."
)
para("1. Самостоятельный вклад автора", True)
para(
    "По результатам обсуждений и проверки материалов подтверждаю самостоятельное выполнение следующих этапов: ____________________________________________"
)
para("_____________________________________________________________________")
para("2. Объём консультаций и применение программных средств", True)
para(
    "Участие руководителя и других лиц в выборе методов, настройке расчётов и проверке интерпретации: _________________________________________________________"
)
para(
    "Средства автоматизации и ИИ, задачи, выполненные с их помощью, и способы самостоятельной проверки автором: ________________________________________"
)
para("3. Владение методикой", True)
para(
    "При обсуждении различий между двумя нулевыми гипотезами, влияния линии X-3873 и ограничений имитации автор показал следующее: ______________________"
)
para("_____________________________________________________________________")
para("4. Заключение", True)
para("Степень самостоятельности и основания оценки: _____________________________")
para("Рекомендация по участию в конкурсе: _____________________________________")
para(supervisor + ", " + m["SupervisorPosition"] + ", " + m["SupervisorDegree"])
para("Подпись  ____________________                         Дата  ____________________")
save("03_supervisor_draft")

create("ОТЗЫВ ВНЕШНЕГО РЕЦЕНЗЕНТА")
para(
    "Проект для независимой оценки работы, представленной на конкурс НИРС", center=True
)
para(title, True, True)
line("Автор", name + ", " + m["StudyGroup"] + ", " + m["University"])
for heading, question in [
    (
        "Актуальность",
        "Почему для доклинических исследований важно отличать эффект комбинации от результата выбора дозового допущения?",
    ),
    (
        "Научная новизна",
        "Что добавляет сопоставление порогов экспозиции, влияния отдельных линий и прогноза к опубликованным подходам?",
    ),
    (
        "Практическая значимость",
        "Для каких задач применимы код, таблицы и диагностика калибровки тестов?",
    ),
    (
        "Сильные стороны",
        "Оцените проверяемость расчётов, отделение подгрупп от независимых данных и обоснованность выводов.",
    ),
    (
        "Слабые стороны и замечания",
        "Как влияют отсутствие повторностей, отбор серий, зависимость ошибок и число имитаций? Какие исправления необходимы?",
    ),
    (
        "Заключение",
        "Укажите, рекомендуете ли Вы работу к участию в конкурсе, и обоснуйте решение.",
    ),
]:
    line(heading + ".", question)
    para("_____________________________________________________________________")
line("ФИО рецензента", "________________________________________________")
line("Должность и учёная степень", "_______________________________________")
line("Место работы", "__________________________________________________")
para("Подпись  _____________________                       Дата  ____________________")
para("Место для печати организации")
save("04_external_review_guide")
