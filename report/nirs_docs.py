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


m = macros("nirs_meta.tex" if (base / "nirs_meta.tex").exists() else "nirs_meta.example.tex")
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
    and chr(8212) not in text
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
    annotation = heading.startswith("АННОТАЦИЯ")
    sec.left_margin = Mm(21.9 if annotation else 28.2)
    sec.right_margin = Mm(15.5 if annotation else 7.4)
    sec.top_margin = Mm(19.1 if annotation else 20.1)
    sec.bottom_margin = Mm(4.9)
    style = doc.styles["Normal"]
    style.font.name = "Times New Roman"
    style.font.size = Pt(12)
    style.paragraph_format.line_spacing = 1
    style.paragraph_format.space_after = Pt(6)
    doc.core_properties.author = ""
    doc.core_properties.title = heading
    para(heading, True, True)


def para(s, bold=False, center=False):
    assert chr(8212) not in s
    p = doc.add_paragraph()
    if center:
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run(s).bold = bold


def line(label, value):
    p = doc.add_paragraph()
    p.add_run(label + "  ").bold = True
    p.add_run(str(value))


def save(filename):
    path = out / (filename + ".docx")
    doc.save(path)


create("АННОТАЦИЯ НАУЧНОЙ РАБОТЫ")
para("на конкурс научно-исследовательских работ студентов", center=True)
for i, (key, value) in enumerate(
    [
        ("Название", title),
        (
            "Государственный рубрикатор научно-технической информации (ГРНТИ)",
            m["Grnti"],
        ),
        ("Вуз", m["University"]),
        ("Год завершения", m["FinalYear"]),
        ("Объём работы", f"{pages} стр."),
        ("Количество приложений", f"{len(app)} (объём {pages - app[0]} стр.)"),
        ("Количество иллюстраций", figs),
        ("Количество таблиц", tables),
        ("Количество источников литературы", refs),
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
line("Наличие документов об использовании научных результатов", "Да / Нет")
para(
    f"Подпись автора  ____________  {name}       Дата  __________"
)
save("01_annotation")

create("СВЕДЕНИЯ ОБ АВТОРЕ И НАУЧНОМ РУКОВОДИТЕЛЕ")
para("работы, представленной на конкурс НИРС", center=True)
para(title, True, True)
para("АВТОР 1", True)
for label, value in [
    ("1. Фамилия", name.split()[0]),
    ("2. Имя", name.split()[1]),
    ("3. Отчество", " ".join(name.split()[2:])),
    ("4. Вуз", m["University"]),
    ("Курс и уровень", m["Course"] + ", " + m["Level"] + ", группа " + m["StudyGroup"]),
    ("Образовательная программа", m["ProgrammeCode"] + " " + m["Programme"]),
    ("5. Телефон", "_______________________"),
    ("Электронная почта", "_____________________________"),
    ("Домашний адрес", "____________________________________________"),
]:
    line(label, value)
para("Научный руководитель", True)
for label, key in [
    ("ФИО", "SupervisorName"),
    ("Учёная степень", "SupervisorDegree"),
    ("Учёное звание", "SupervisorRank"),
    ("Должность", "SupervisorPosition"),
]:
    line(label, m[key])
line("Организация", "______________________________________________")
line("Телефон и электронная почта", "________________________________")
para("")
para("Проректор по науке и инновациям             " + m["ViceRector"], True)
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
        "Обоснуйте рекомендацию к участию в конкурсе или публикации либо укажите причины отказа.",
    ),
]:
    line(heading + ".", question)
    para("_____________________________________________________________________")
line("ФИО рецензента", "________________________________________________")
line("Должность", "_______________________________________")
line("Профиль и опыт работы", "__________________________________________")
line("Место работы", "__________________________________________________")
para("Подпись  _____________________                       Дата  ____________________")
para("Печать организации по месту работы рецензента")
save("04_external_review_guide")
