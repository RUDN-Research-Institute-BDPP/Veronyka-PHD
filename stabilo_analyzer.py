# -*- coding: utf-8 -*-
"""
Стабилометрический анализатор (данные "Стабилан").

Загружает базу вида:
    База/
        ФИО/
            1/
                зг, ог, миш, неуст_зг (или "неуст зг"), неуст_ог (или "неуст ог")
            2/
                ...
Файлы — две колонки (X, Y координаты ЦД в мм), разделитель — пробелы/табы.

Возможности:
  * просмотр статокинезиограммы (траектории ЦД) по любому испытуемому/точке/тесту;
  * расчёт стандартных стабилометрических параметров;
  * наложение и сравнение нескольких проб на одном графике + таблица сравнения;
  * экспорт всех параметров базы в CSV.

Автор: сгенерировано для исследовательской задачи. Свободно правьте под себя.
"""

import os
import csv
import numpy as np

import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.patches import Ellipse

# --------------------------------------------------------------------------- #
#  Константы тестов
# --------------------------------------------------------------------------- #

# ключ -> человекочитаемое название
TEST_KEYS = ["зг", "ог", "миш", "неуст_зг", "неуст_ог"]
TEST_NAMES = {
    "зг":       "Закрытые глаза",
    "ог":       "Открытые глаза",
    "миш":      "Мишень",
    "неуст_зг": "Закрытые глаза (неуст. опора)",
    "неуст_ог": "Открытые глаза (неуст. опора)",
}
# цвета для наложения в режиме сравнения
PALETTE = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e",
           "#17becf", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22"]

DEFAULT_FS = 50.0  # Гц, частота дискретизации по умолчанию для "Стабилана"

# Блоки таблицы сравнения (шаблон Ромберга):
#   (заголовок блока, [(подпись "глаза", ключ теста), ...])
# У "устойчивого"/"неустойчивого" два столбца ГО/ГЗ (для Ромберга),
# у "Мишени" деления нет — один столбец на точку.
CMP_GROUPS = [
    ("Тест устойчивый",   [("ГО", "ог"),        ("ГЗ", "зг")]),
    ("Тест неустойчивый", [("ГО", "неуст_ог"),  ("ГЗ", "неуст_зг")]),
    ("Мишень",            [("", "миш")]),
]


# --------------------------------------------------------------------------- #
#  Разбор структуры базы и загрузка файлов
# --------------------------------------------------------------------------- #

def match_test(fname):
    """По имени файла определить тип теста. Терпимо к пробелам/подчёркиваниям/расширениям."""
    s = fname.lower().strip()
    s = s.replace("_", " ").replace(".", " ")
    s = " ".join(s.split())
    if "неуст" in s:
        if "зг" in s:
            return "неуст_зг"
        if "ог" in s:
            return "неуст_ог"
        return None
    if "миш" in s:
        return "миш"
    if s == "зг" or s.startswith("зг "):
        return "зг"
    if s == "ог" or s.startswith("ог "):
        return "ог"
    # запасной вариант — точное совпадение слова
    words = s.split()
    if "зг" in words:
        return "зг"
    if "ог" in words:
        return "ог"
    return None


def natural_key(s):
    """Ключ для 'человеческой' сортировки: '2' < '10'."""
    import re
    return [int(t) if t.isdigit() else t.lower()
            for t in re.split(r"(\d+)", str(s))]


def scan_db(root):
    """Сканирует папку базы.
    Возвращает OrderedDict: subject -> {point -> {test_key -> filepath}}.
    """
    from collections import OrderedDict
    db = OrderedDict()
    if not os.path.isdir(root):
        return db
    for subj in sorted(os.listdir(root), key=natural_key):
        subj_path = os.path.join(root, subj)
        if not os.path.isdir(subj_path):
            continue
        points = OrderedDict()
        for pt in sorted(os.listdir(subj_path), key=natural_key):
            pt_path = os.path.join(subj_path, pt)
            if not os.path.isdir(pt_path):
                continue
            tests = {}
            for fn in os.listdir(pt_path):
                fp = os.path.join(pt_path, fn)
                if not os.path.isfile(fp):
                    continue
                key = match_test(fn)
                if key and key not in tests:
                    tests[key] = fp
            if tests:
                points[pt] = tests
        if points:
            db[subj] = points
    return db


def load_xy(path):
    """Читает файл ЦД -> (x, y) массивы. Терпим к запятой-десятичной и лишним колонкам."""
    xs, ys = [], []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            p = s.split()
            if len(p) < 2:
                continue
            try:
                x = float(p[0]); y = float(p[1])
            except ValueError:
                try:
                    x = float(p[0].replace(",", "."))
                    y = float(p[1].replace(",", "."))
                except ValueError:
                    continue
            xs.append(x); ys.append(y)
    return np.asarray(xs, dtype=float), np.asarray(ys, dtype=float)


# --------------------------------------------------------------------------- #
#  Расчёт стабилометрических параметров
# --------------------------------------------------------------------------- #

# спецификация параметров: (ключ, подпись, единица, группа)
G_POS = "Положение ЦД"
G_SCAT = "Разброс / амплитуда"
G_PATH = "Траектория и скорость"
G_AREA = "Площадь и эллипс"
G_FREQ = "Частотные показатели"

PARAM_SPEC = [
    ("x_mean",        "X — среднее (фронталь)",                 "мм",    G_POS),
    ("y_mean",        "Y — среднее (сагитталь)",                "мм",    G_POS),

    ("qx",            "Qx — СКО по фронтали (X)",               "мм",    G_SCAT),
    ("qy",            "Qy — СКО по сагиттали (Y)",              "мм",    G_SCAT),
    ("mdist_x",       "Ср. |отклонение| по X (MDIST-ML)",       "мм",    G_SCAT),
    ("mdist_y",       "Ср. |отклонение| по Y (MDIST-AP)",       "мм",    G_SCAT),
    ("r_mean",        "Средний разброс (MDIST)",                "мм",    G_SCAT),
    ("rms_r",         "RMS результирующего отклонения (RDIST)", "мм",    G_SCAT),
    ("r_std",         "R — разброс (СКО радиус-вектора)",       "мм",    G_SCAT),
    ("r_max",         "Rmax — макс. отклонение",                "мм",    G_SCAT),
    ("range_x",       "Размах по X",                            "мм",    G_SCAT),
    ("range_y",       "Размах по Y",                            "мм",    G_SCAT),
    ("range_r",       "Размах радиус-вектора",                  "мм",    G_SCAT),
    ("ratio_qy_qx",   "Qy/Qx (сагитталь/фронталь)",             "",      G_SCAT),

    ("length",        "L — длина статокинезиограммы",           "мм",    G_PATH),
    ("path_x",        "Длина пути по фронтали (X)",             "мм",    G_PATH),
    ("path_y",        "Длина пути по сагиттали (Y)",            "мм",    G_PATH),
    ("v_mean",        "V — средняя скорость ЦД",                "мм/с",  G_PATH),
    ("v_x",           "Ср. скорость по фронтали (X)",           "мм/с",  G_PATH),
    ("v_y",           "Ср. скорость по сагиттали (Y)",          "мм/с",  G_PATH),
    ("v_max",         "Макс. мгновенная скорость",              "мм/с",  G_PATH),
    ("duration",      "Длительность записи",                    "с",     G_PATH),
    ("n",             "Число отсчётов",                         "",      G_PATH),

    ("area",          "S — площадь доверит. эллипса",           "мм²",   G_AREA),
    ("ell_a",         "Большая полуось эллипса",                "мм",    G_AREA),
    ("ell_b",         "Малая полуось эллипса",                  "мм",    G_AREA),
    ("ell_angle",     "Угол наклона эллипса",                   "град",  G_AREA),
    ("sway_area",     "Заметаемая площадь / время (AREA-SW)",   "мм²/с", G_AREA),
    ("lfs",           "LFS — длина / площадь",                  "1/мм",  G_AREA),

    ("f_peak_x",      "Частота пика спектра, X",                "Гц",    G_FREQ),
    ("f_mean_x",      "Средняя частота, X",                     "Гц",    G_FREQ),
    ("f_med_x",       "Медианная частота (50% мощн.), X",       "Гц",    G_FREQ),
    ("f95_x",         "Частота 95% мощности, X",                "Гц",    G_FREQ),
    ("f_peak_y",      "Частота пика спектра, Y",                "Гц",    G_FREQ),
    ("f_mean_y",      "Средняя частота, Y",                     "Гц",    G_FREQ),
    ("f_med_y",       "Медианная частота (50% мощн.), Y",       "Гц",    G_FREQ),
    ("f95_y",         "Частота 95% мощности, Y",                "Гц",    G_FREQ),
]

PARAM_GROUPS = [G_POS, G_SCAT, G_PATH, G_AREA, G_FREQ]


def _spectral(sig, fs):
    """Частотные показатели сигнала: (пик, средняя, медианная, 95%)."""
    nan = float("nan")
    n = len(sig)
    if n < 4:
        return nan, nan, nan, nan
    s = sig - sig.mean()
    freqs = np.fft.rfftfreq(n, d=1.0 / fs)
    psd = np.abs(np.fft.rfft(s)) ** 2
    # убираем постоянную составляющую (f = 0)
    freqs, psd = freqs[1:], psd[1:]
    total = psd.sum()
    if total <= 0 or len(freqs) == 0:
        return nan, nan, nan, nan
    peak = float(freqs[int(np.argmax(psd))])
    mean = float((freqs * psd).sum() / total)          # первый момент m1/m0
    cum = np.cumsum(psd) / total
    med = float(freqs[min(int(np.searchsorted(cum, 0.5)), len(freqs) - 1)])
    f95 = float(freqs[min(int(np.searchsorted(cum, 0.95)), len(freqs) - 1)])
    return peak, mean, med, f95


def _chi2_for(conf):
    """χ² для доверительного эллипса при 2 ст. свободы: -2·ln(1 - p)."""
    p = float(conf) / 100.0
    p = min(max(p, 0.01), 0.999)   # разумные границы
    import math
    return -2.0 * math.log(1.0 - p)


def compute_params(x, y, fs=DEFAULT_FS, conf=95.0):
    """Возвращает (dict параметров, dict геометрии эллипса).

    conf — уровень доверия эллипса рассеяния в процентах (напр. 95, 90, 68).
    """
    n = len(x)
    out = {k: float("nan") for k, *_ in PARAM_SPEC}
    ellipse = None
    if n < 2:
        out["n"] = n
        return out, ellipse

    T = n / float(fs)
    mx, my = float(x.mean()), float(y.mean())
    dx, dy = x - mx, y - my
    r = np.hypot(dx, dy)

    # длины путей и скорости
    ddx, ddy = np.diff(x), np.diff(y)
    seg = np.hypot(ddx, ddy)
    L = float(seg.sum())
    path_x = float(np.abs(ddx).sum())
    path_y = float(np.abs(ddy).sum())
    v_max = float(seg.max() * fs) if len(seg) else float("nan")

    # доверительный (предсказательный) эллипс через ковариацию
    cov = np.cov(x, y)                      # 2x2, ddof=1
    evals, evecs = np.linalg.eigh(cov)      # по возрастанию
    evals = np.clip(evals, 0.0, None)
    chi2 = _chi2_for(conf)                  # χ² из заданного процента
    a = float(np.sqrt(chi2 * evals[1]))     # большая полуось
    b = float(np.sqrt(chi2 * evals[0]))     # малая полуось
    S = float(np.pi * a * b)
    vec = evecs[:, 1]                       # направление большой оси
    angle = float(np.degrees(np.arctan2(vec[1], vec[0])))

    # заметаемая площадь в ед. времени (Prieto AREA-SW):
    # 1/(2T) * Σ |x_i·y_{i+1} − x_{i+1}·y_i| (координаты относительно центра)
    if T > 0 and n >= 2:
        sway = float(np.abs(dx[:-1] * dy[1:] - dx[1:] * dy[:-1]).sum() / (2.0 * T))
    else:
        sway = float("nan")

    # спектральные показатели по осям
    fpx, fmx, fmedx, f95x = _spectral(x, fs)
    fpy, fmy, fmedy, f95y = _spectral(y, fs)

    qx, qy = float(x.std(ddof=1)), float(y.std(ddof=1))
    out.update(
        x_mean=mx, y_mean=my,
        qx=qx, qy=qy,
        mdist_x=float(np.abs(dx).mean()), mdist_y=float(np.abs(dy).mean()),
        r_mean=float(r.mean()), rms_r=float(np.sqrt((r ** 2).mean())),
        r_std=float(r.std(ddof=1)), r_max=float(r.max()),
        range_x=float(x.max() - x.min()), range_y=float(y.max() - y.min()),
        range_r=float(r.max() - r.min()),
        ratio_qy_qx=float(qy / qx) if qx > 0 else float("nan"),
        length=L, path_x=path_x, path_y=path_y,
        v_mean=L / T if T > 0 else float("nan"),
        v_x=path_x / T if T > 0 else float("nan"),
        v_y=path_y / T if T > 0 else float("nan"),
        v_max=v_max, duration=T, n=n,
        area=S, ell_a=a, ell_b=b, ell_angle=angle,
        sway_area=sway, lfs=L / S if S > 0 else float("nan"),
        f_peak_x=fpx, f_mean_x=fmx, f_med_x=fmedx, f95_x=f95x,
        f_peak_y=fpy, f_mean_y=fmy, f_med_y=fmedy, f95_y=f95y,
    )
    ellipse = dict(center=(mx, my), width=2 * a, height=2 * b, angle=angle)
    return out, ellipse


def fmt(val):
    """Форматирование значения для таблицы."""
    if val is None:
        return ""
    if isinstance(val, float):
        if np.isnan(val):
            return "—"
        if abs(val) >= 1000:
            return f"{val:.0f}"
        if abs(val) >= 100:
            return f"{val:.1f}"
        if abs(val) >= 1:
            return f"{val:.2f}"
        return f"{val:.3f}"
    return str(val)


# --------------------------------------------------------------------------- #
#  Основное окно приложения
# --------------------------------------------------------------------------- #

class StabiloApp(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Стабилометрический анализатор")
        self.geometry("1280x820")
        self.minsize(1080, 680)

        self.db = {}
        self.db_root = None
        self.fs_var = tk.StringVar(value=str(int(DEFAULT_FS)))
        self.conf_var = tk.StringVar(value="95")

        self._build_toolbar()

        self.nb = ttk.Notebook(self)
        self.nb.pack(fill="both", expand=True, padx=6, pady=(0, 6))

        self.tab_view = ttk.Frame(self.nb)
        self.tab_cmp = ttk.Frame(self.nb)
        self.nb.add(self.tab_view, text="  Просмотр  ")
        self.nb.add(self.tab_cmp, text="  Сравнение  ")

        self._build_view_tab()
        self._build_compare_tab()

        self._set_status("Откройте папку базы данных, чтобы начать.")

    # ---- верхняя панель --------------------------------------------------- #
    def _build_toolbar(self):
        bar = ttk.Frame(self)
        bar.pack(fill="x", padx=6, pady=6)

        ttk.Button(bar, text="Открыть базу данных…",
                   command=self.open_db).pack(side="left")

        self.path_lbl = ttk.Label(bar, text="База не загружена", foreground="#666")
        self.path_lbl.pack(side="left", padx=10)

        ttk.Button(bar, text="Экспорт в Excel…",
                   command=self.export_dialog).pack(side="right")

        # --- параметр эллипса ---
        ttk.Label(bar, text="%").pack(side="right", padx=(2, 10))
        conf_entry = ttk.Entry(bar, width=5, textvariable=self.conf_var, justify="center")
        conf_entry.pack(side="right")
        conf_entry.bind("<Return>", lambda e: self._on_settings_change())
        conf_entry.bind("<FocusOut>", lambda e: self._on_settings_change())
        ttk.Label(bar, text="Эллипс, уровень:").pack(side="right", padx=(12, 4))

        # --- частота дискретизации ---
        ttk.Label(bar, text="Гц").pack(side="right", padx=(2, 10))
        fs_entry = ttk.Entry(bar, width=6, textvariable=self.fs_var, justify="center")
        fs_entry.pack(side="right")
        fs_entry.bind("<Return>", lambda e: self._on_settings_change())
        fs_entry.bind("<FocusOut>", lambda e: self._on_settings_change())
        ttk.Label(bar, text="Частота дискретизации:").pack(side="right", padx=(0, 4))

        self.status = ttk.Label(self, text="", relief="sunken", anchor="w")
        self.status.pack(side="bottom", fill="x")

    def _set_status(self, txt):
        self.status.config(text="  " + txt)

    def get_fs(self):
        try:
            v = float(self.fs_var.get().replace(",", "."))
            return v if v > 0 else DEFAULT_FS
        except ValueError:
            return DEFAULT_FS

    def get_conf(self):
        try:
            v = float(self.conf_var.get().replace(",", "."))
            return v if 0 < v < 100 else 95.0
        except ValueError:
            return 95.0

    def _on_settings_change(self):
        # пересчитать текущие виды при смене частоты или уровня эллипса
        self._refresh_view()
        self._refresh_compare()

    # ---- вкладка "Просмотр" ----------------------------------------------- #
    def _build_view_tab(self):
        left = ttk.Frame(self.tab_view, width=240)
        left.pack(side="left", fill="y", padx=6, pady=6)
        left.pack_propagate(False)

        ttk.Label(left, text="Испытуемый:").pack(anchor="w")
        self.subj_cb = ttk.Combobox(left, state="readonly")
        self.subj_cb.pack(fill="x", pady=(0, 8))
        self.subj_cb.bind("<<ComboboxSelected>>", lambda e: self._on_subject_change())

        ttk.Label(left, text="Точка (номер измерения):").pack(anchor="w")
        self.point_cb = ttk.Combobox(left, state="readonly")
        self.point_cb.pack(fill="x", pady=(0, 8))
        self.point_cb.bind("<<ComboboxSelected>>", lambda e: self._on_point_change())

        ttk.Label(left, text="Тест:").pack(anchor="w", pady=(4, 0))
        self.test_var = tk.StringVar(value="")
        self.test_radios = {}
        self.test_frame = ttk.Frame(left)
        self.test_frame.pack(fill="x")
        for k in TEST_KEYS:
            rb = ttk.Radiobutton(self.test_frame, text=TEST_NAMES[k], value=k,
                                 variable=self.test_var,
                                 command=self._refresh_view)
            rb.pack(anchor="w", pady=1)
            self.test_radios[k] = rb

        # правая часть таблицы параметров
        right = ttk.Frame(self.tab_view, width=340)
        right.pack(side="right", fill="y", padx=6, pady=6)
        right.pack_propagate(False)
        ttk.Label(right, text="Параметры", font=("", 10, "bold")).pack(anchor="w")

        cols = ("val",)
        tree_wrap = ttk.Frame(right)
        tree_wrap.pack(fill="both", expand=True, pady=4)
        vsb = ttk.Scrollbar(tree_wrap, orient="vertical")
        self.tree = ttk.Treeview(tree_wrap, columns=cols, show="tree headings",
                                 height=30, yscrollcommand=vsb.set)
        vsb.config(command=self.tree.yview)
        vsb.pack(side="right", fill="y")
        self.tree.heading("#0", text="Показатель")
        self.tree.heading("val", text="Значение")
        self.tree.column("#0", width=210, anchor="w")
        self.tree.column("val", width=110, anchor="e")
        self.tree.pack(side="left", fill="both", expand=True)

        # центр — график
        center = ttk.Frame(self.tab_view)
        center.pack(side="left", fill="both", expand=True, padx=6, pady=6)
        self.fig = Figure(figsize=(6, 6), dpi=100)
        self.ax = self.fig.add_subplot(111)
        self._init_axes(self.ax, "Статокинезиограмма")
        self.canvas = FigureCanvasTkAgg(self.fig, master=center)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        toolbar = NavigationToolbar2Tk(self.canvas, center)
        toolbar.update()

    def _init_axes(self, ax, title):
        ax.clear()
        ax.set_title(title)
        ax.set_xlabel("Фронталь X, мм")
        ax.set_ylabel("Сагитталь Y, мм")
        ax.set_aspect("equal", adjustable="datalim")
        ax.grid(True, ls=":", alpha=0.6)
        ax.axhline(0, color="#bbb", lw=0.8)
        ax.axvline(0, color="#bbb", lw=0.8)

    # ---- вкладка "Сравнение" ---------------------------------------------- #
    def _build_compare_tab(self):
        left = ttk.Frame(self.tab_cmp, width=300)
        left.pack(side="left", fill="y", padx=6, pady=6)
        left.pack_propagate(False)

        ttk.Label(left, text="Доступные пробы (Ctrl/Shift — множественный выбор):"
                  ).pack(anchor="w")
        lb_frame = ttk.Frame(left)
        lb_frame.pack(fill="both", expand=True, pady=4)
        sb = ttk.Scrollbar(lb_frame, orient="vertical")
        self.cmp_list = tk.Listbox(lb_frame, selectmode="extended",
                                   yscrollcommand=sb.set, activestyle="none")
        sb.config(command=self.cmp_list.yview)
        sb.pack(side="right", fill="y")
        self.cmp_list.pack(side="left", fill="both", expand=True)

        btns = ttk.Frame(left)
        btns.pack(fill="x")
        ttk.Button(btns, text="Показать сравнение",
                   command=self._refresh_compare).pack(side="left", expand=True, fill="x")
        ttk.Button(btns, text="Снять выбор",
                   command=lambda: self.cmp_list.selection_clear(0, "end")
                   ).pack(side="left", expand=True, fill="x")

        # правая часть — таблица сравнения
        right = ttk.Frame(self.tab_cmp)
        right.pack(side="right", fill="both", expand=False, padx=6, pady=6)
        ttk.Label(right, text="Сравнение параметров", font=("", 10, "bold")).pack(anchor="w")
        cmp_wrap = ttk.Frame(right)
        cmp_wrap.pack(fill="both", expand=True, pady=4)
        vsb2 = ttk.Scrollbar(cmp_wrap, orient="vertical")
        self.cmp_tree = ttk.Treeview(cmp_wrap, show="tree headings", height=30,
                                     yscrollcommand=vsb2.set)
        vsb2.config(command=self.cmp_tree.yview)
        vsb2.pack(side="right", fill="y")
        self.cmp_tree.pack(side="left", fill="both", expand=True)
        self.cmp_tree_scroll = ttk.Scrollbar(right, orient="horizontal",
                                             command=self.cmp_tree.xview)
        self.cmp_tree.configure(xscrollcommand=self.cmp_tree_scroll.set)
        self.cmp_tree_scroll.pack(fill="x")

        # центр — наложенные графики
        center = ttk.Frame(self.tab_cmp)
        center.pack(side="left", fill="both", expand=True, padx=6, pady=6)
        self.fig2 = Figure(figsize=(6, 6), dpi=100)
        self.ax2 = self.fig2.add_subplot(111)
        self._init_axes(self.ax2, "Наложение траекторий")
        self.canvas2 = FigureCanvasTkAgg(self.fig2, master=center)
        self.canvas2.get_tk_widget().pack(fill="both", expand=True)
        NavigationToolbar2Tk(self.canvas2, center).update()

    # ------------------------------------------------------------------ #
    #  Загрузка базы
    # ------------------------------------------------------------------ #
    def open_db(self):
        folder = filedialog.askdirectory(title="Выберите папку с базой данных")
        if not folder:
            return
        db = scan_db(folder)
        if not db:
            messagebox.showwarning(
                "Пустая база",
                "В выбранной папке не найдено подходящих файлов.\n\n"
                "Ожидается структура:\n  База / ФИО / <номер> / (зг, ог, миш, неуст_зг, неуст_ог)")
            return
        self.db = db
        self.db_root = folder
        n_subj = len(db)
        n_files = sum(len(t) for s in db.values() for t in s.values())
        self.path_lbl.config(text=f"{os.path.basename(folder) or folder}  "
                                   f"({n_subj} исп., {n_files} проб)")
        self._set_status(f"Загружено: {n_subj} испытуемых, {n_files} файлов.")

        # заполнить combobox испытуемых
        self.subj_cb["values"] = list(db.keys())
        self.subj_cb.current(0)
        self._on_subject_change()

        # заполнить список сравнения
        self._fill_compare_list()

    def _fill_compare_list(self):
        self.cmp_list.delete(0, "end")
        self.cmp_index = []   # параллельный список (subj, point, key)
        for subj, points in self.db.items():
            for pt, tests in points.items():
                for k in TEST_KEYS:
                    if k in tests:
                        self.cmp_list.insert(
                            "end", f"{subj}  •  т.{pt}  •  {TEST_NAMES[k]}")
                        self.cmp_index.append((subj, pt, k))

    # ------------------------------------------------------------------ #
    #  Просмотр: реакции на выбор
    # ------------------------------------------------------------------ #
    def _on_subject_change(self):
        subj = self.subj_cb.get()
        if subj not in self.db:
            return
        points = list(self.db[subj].keys())
        self.point_cb["values"] = points
        if points:
            self.point_cb.current(0)
        self._on_point_change()

    def _on_point_change(self):
        subj = self.subj_cb.get()
        pt = self.point_cb.get()
        tests = self.db.get(subj, {}).get(pt, {})
        # включить/выключить радиокнопки в зависимости от наличия файлов
        first_available = None
        for k in TEST_KEYS:
            if k in tests:
                self.test_radios[k].state(["!disabled"])
                if first_available is None:
                    first_available = k
            else:
                self.test_radios[k].state(["disabled"])
        # если текущий выбор недоступен — переключиться на первый доступный
        if self.test_var.get() not in tests:
            self.test_var.set(first_available or "")
        self._refresh_view()

    def _current_selection(self):
        subj = self.subj_cb.get()
        pt = self.point_cb.get()
        k = self.test_var.get()
        tests = self.db.get(subj, {}).get(pt, {})
        if k in tests:
            return subj, pt, k, tests[k]
        return None

    def _refresh_view(self):
        sel = self._current_selection()
        self._init_axes(self.ax, "Статокинезиограмма")
        for i in self.tree.get_children():
            self.tree.delete(i)
        if not sel:
            self.canvas.draw()
            return
        subj, pt, k, path = sel
        x, y = load_xy(path)
        if len(x) < 2:
            self._set_status(f"Файл пуст или некорректен: {path}")
            self.canvas.draw()
            return
        params, ell = compute_params(x, y, self.get_fs(), self.get_conf())

        # график
        self.ax.plot(x, y, lw=0.7, color="#1f77b4", alpha=0.85)
        self.ax.plot(params["x_mean"], params["y_mean"], "o",
                     color="#d62728", ms=7, label="центр ЦД")
        self.ax.plot(x[0], y[0], "s", color="#2ca02c", ms=6, label="старт")
        self.ax.plot(x[-1], y[-1], "^", color="#000000", ms=6, label="финиш")
        if ell:
            e = Ellipse(ell["center"], ell["width"], ell["height"],
                        angle=ell["angle"], fill=False, color="#d62728",
                        lw=1.5, ls="--", label=f"{self.get_conf():g}% эллипс")
            self.ax.add_patch(e)
        self.ax.set_title(f"{subj} — т.{pt} — {TEST_NAMES[k]}")
        self.ax.legend(loc="upper right", fontsize=8, framealpha=0.9)
        self.canvas.draw()

        # таблица параметров (сгруппированная)
        for grp in PARAM_GROUPS:
            parent = self.tree.insert("", "end", text=grp, open=True,
                                      tags=("group",))
            for key, label, unit, g in PARAM_SPEC:
                if g != grp:
                    continue
                v = fmt(params[key])
                if unit:
                    v = f"{v} {unit}"
                self.tree.insert(parent, "end", text="   " + label, values=(v,))
        self.tree.tag_configure("group", background="#eef2f7", font=("", 9, "bold"))

        self._set_status(f"{subj} / т.{pt} / {TEST_NAMES[k]} — {len(x)} отсчётов, "
                         f"fs={self.get_fs():g} Гц.")

    # ------------------------------------------------------------------ #
    #  Сравнение
    # ------------------------------------------------------------------ #
    def _refresh_compare(self):
        idx = self.cmp_list.curselection()
        self._init_axes(self.ax2, "Наложение траекторий")
        # очистить таблицу
        for i in self.cmp_tree.get_children():
            self.cmp_tree.delete(i)
        if not idx:
            self.canvas2.draw()
            return

        selected = [self.cmp_index[i] for i in idx]
        results = []   # (label, params)
        for n, (subj, pt, k) in enumerate(selected):
            path = self.db[subj][pt][k]
            x, y = load_xy(path)
            if len(x) < 2:
                continue
            params, ell = compute_params(x, y, self.get_fs(), self.get_conf())
            color = PALETTE[n % len(PALETTE)]
            label = f"{subj}/т.{pt}/{TEST_NAMES[k]}"
            short = f"{subj[:10]}·т{pt}·{k}"
            self.ax2.plot(x, y, lw=0.7, color=color, alpha=0.75, label=label)
            self.ax2.plot(params["x_mean"], params["y_mean"], "o",
                          color=color, ms=6, mec="black", mew=0.5)
            if ell:
                e = Ellipse(ell["center"], ell["width"], ell["height"],
                            angle=ell["angle"], fill=False, color=color,
                            lw=1.2, ls="--", alpha=0.8)
                self.ax2.add_patch(e)
            results.append((short, params))

        if results:
            self.ax2.legend(loc="upper right", fontsize=7, framealpha=0.9)
        self.canvas2.draw()

        # таблица сравнения: строки — параметры, столбцы — пробы
        col_ids = [f"c{i}" for i in range(len(results))]
        self.cmp_tree.configure(columns=col_ids)
        self.cmp_tree.heading("#0", text="Показатель")
        self.cmp_tree.column("#0", width=230, anchor="w", stretch=False)
        for cid, (short, _) in zip(col_ids, results):
            self.cmp_tree.heading(cid, text=short)
            self.cmp_tree.column(cid, width=110, anchor="e", stretch=False)

        for grp in PARAM_GROUPS:
            parent = self.cmp_tree.insert("", "end", text=grp, open=True,
                                          tags=("group",))
            for key, label, unit, g in PARAM_SPEC:
                if g != grp:
                    continue
                vals = []
                for _, params in results:
                    v = fmt(params[key])
                    vals.append(v)
                self.cmp_tree.insert(parent, "end",
                                     text="   " + label + (f", {unit}" if unit else ""),
                                     values=vals)
        self.cmp_tree.tag_configure("group", background="#eef2f7", font=("", 9, "bold"))
        self._set_status(f"Сравнение: {len(results)} проб.")

    # ------------------------------------------------------------------ #
    #  Экспорт в Excel
    # ------------------------------------------------------------------ #
    def export_dialog(self):
        if not self.db:
            messagebox.showinfo("Нет данных", "Сначала загрузите базу данных.")
            return
        dlg = tk.Toplevel(self)
        dlg.title("Экспорт в Excel")
        dlg.transient(self)
        dlg.grab_set()
        dlg.resizable(False, False)

        ttk.Label(dlg, text="Что выгрузить?", font=("", 11, "bold")).pack(
            padx=24, pady=(18, 10))

        f1 = ttk.Frame(dlg); f1.pack(fill="x", padx=24)
        ttk.Label(f1, text="Все данные — по строке на каждую пробу,\n"
                           "все параметры в колонках.",
                  foreground="#555", justify="left").pack(anchor="w")
        ttk.Button(f1, text="Все данные (полная таблица)",
                   command=lambda: (dlg.destroy(), self._export_full_xlsx())
                   ).pack(fill="x", pady=(6, 12))

        ttk.Separator(dlg).pack(fill="x", padx=24)

        f2 = ttk.Frame(dlg); f2.pack(fill="x", padx=24)
        ttk.Label(f2, text="Таблица сравнения — по шаблону Ромберга:\n"
                           "пациенты × тесты × параметры × точки × ГО/ГЗ.",
                  foreground="#555", justify="left").pack(anchor="w", pady=(12, 0))
        ttk.Button(f2, text="Таблица сравнения…",
                   command=lambda: (dlg.destroy(), self._open_comparison_dialog())
                   ).pack(fill="x", pady=(6, 18))

    # ---- полная таблица (все параметры) ----------------------------------- #
    def _export_full_xlsx(self):
        path = filedialog.asksaveasfilename(
            title="Сохранить все параметры", defaultextension=".xlsx",
            filetypes=[("Excel", "*.xlsx")], initialfile="стабило_параметры.xlsx")
        if not path:
            return
        try:
            from openpyxl import Workbook
            from openpyxl.styles import Font, Alignment, PatternFill
        except ImportError:
            messagebox.showerror("Нет openpyxl",
                                 "Для экспорта в Excel установите пакет:\n"
                                 "pip install openpyxl")
            return
        fs, conf = self.get_fs(), self.get_conf()
        wb = Workbook(); ws = wb.active; ws.title = "Параметры"
        header = ["Испытуемый", "Точка", "Тест"] + \
                 [f"{label}, {unit}" if unit else label
                  for _, label, unit, _ in PARAM_SPEC]
        ws.append(header)
        n_rows = 0
        for subj, points in self.db.items():
            for pt, tests in points.items():
                for k in TEST_KEYS:
                    if k not in tests:
                        continue
                    x, y = load_xy(tests[k])
                    if len(x) < 2:
                        continue
                    params, _ = compute_params(x, y, fs, conf)
                    row = [subj, pt, TEST_NAMES[k]]
                    for key, *_ in PARAM_SPEC:
                        v = params[key]
                        # числа пишем как числа -> Excel не превращает их в даты
                        row.append(None if (isinstance(v, float) and np.isnan(v))
                                   else (round(v, 4) if isinstance(v, float) else v))
                    ws.append(row)
                    n_rows += 1
        bold = Font(name="Arial", bold=True)
        for c in ws[1]:
            c.font = bold
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            c.fill = PatternFill("solid", fgColor="DDE6F0")
        ws.freeze_panes = "D2"
        ws.row_dimensions[1].height = 42
        ws.column_dimensions["A"].width = 22
        ws.column_dimensions["B"].width = 8
        ws.column_dimensions["C"].width = 24
        from openpyxl.utils import get_column_letter
        for i in range(len(PARAM_SPEC)):
            ws.column_dimensions[get_column_letter(4 + i)].width = 13
        try:
            wb.save(path)
        except Exception as ex:
            messagebox.showerror("Ошибка записи", str(ex))
            return
        messagebox.showinfo("Готово", f"Сохранено проб: {n_rows}\n{path}")
        self._set_status(f"Экспортировано {n_rows} проб в {os.path.basename(path)}")

    # ---- диалог настройки таблицы сравнения ------------------------------- #
    def _open_comparison_dialog(self):
        subjects = list(self.db.keys())
        all_points = sorted({pt for pts in self.db.values() for pt in pts},
                            key=natural_key)
        param_keys = [k for k, *_ in PARAM_SPEC]
        param_labels = [lbl for _, lbl, *_ in PARAM_SPEC]

        dlg = tk.Toplevel(self)
        dlg.title("Таблица сравнения — настройка")
        dlg.transient(self); dlg.grab_set()
        dlg.geometry("860x540")

        cont = ttk.Frame(dlg); cont.pack(fill="both", expand=True, padx=10, pady=10)
        for col in range(3):
            cont.columnconfigure(col, weight=1)
        cont.rowconfigure(0, weight=1)

        def make_list(parent, title, items, col, preselect=None):
            fr = ttk.LabelFrame(parent, text=title)
            fr.grid(row=0, column=col, sticky="nsew", padx=4)
            fr.rowconfigure(0, weight=1); fr.columnconfigure(0, weight=1)
            sb = ttk.Scrollbar(fr, orient="vertical")
            lb = tk.Listbox(fr, selectmode="extended", yscrollcommand=sb.set,
                            activestyle="none", exportselection=False)
            sb.config(command=lb.yview)
            lb.grid(row=0, column=0, sticky="nsew"); sb.grid(row=0, column=1, sticky="ns")
            for it in items:
                lb.insert("end", it)
            if preselect == "all":
                lb.selection_set(0, "end")
            elif isinstance(preselect, (list, tuple)):
                for idx in preselect:
                    lb.selection_set(idx)
            btns = ttk.Frame(fr); btns.grid(row=1, column=0, columnspan=2, sticky="ew", pady=3)
            ttk.Button(btns, text="Все",
                       command=lambda: lb.selection_set(0, "end")).pack(side="left", expand=True, fill="x")
            ttk.Button(btns, text="Сброс",
                       command=lambda: lb.selection_clear(0, "end")).pack(side="left", expand=True, fill="x")
            return lb

        subj_lb = make_list(cont, "Пациенты", subjects, 0, preselect="all")
        # по умолчанию — параметры из шаблона: площадь эллипса и средняя скорость
        default_params = [i for i, k in enumerate(param_keys) if k in ("area", "v_mean")]
        param_lb = make_list(cont, "Параметры", param_labels, 1,
                             preselect=default_params or [0])
        point_lb = make_list(cont, "Точки", all_points, 2, preselect="all")

        bottom = ttk.Frame(dlg); bottom.pack(fill="x", padx=10, pady=(0, 10))

        def generate():
            s_sel = [subjects[i] for i in subj_lb.curselection()]
            p_sel = [param_keys[i] for i in param_lb.curselection()]
            pt_sel = [all_points[i] for i in point_lb.curselection()]
            if not s_sel or not p_sel or not pt_sel:
                messagebox.showwarning("Не выбрано",
                                       "Выберите хотя бы одного пациента, один параметр и одну точку.",
                                       parent=dlg)
                return
            path = filedialog.asksaveasfilename(
                title="Сохранить таблицу сравнения", defaultextension=".xlsx",
                filetypes=[("Excel", "*.xlsx")], initialfile="таблица_сравнения.xlsx",
                parent=dlg)
            if not path:
                return
            dlg.destroy()
            self._build_comparison_xlsx(s_sel, p_sel, pt_sel, path)

        ttk.Button(bottom, text="Сформировать таблицу", command=generate).pack(side="right")
        ttk.Button(bottom, text="Отмена", command=dlg.destroy).pack(side="right", padx=6)

    # ---- построение таблицы сравнения по шаблону -------------------------- #
    def _build_comparison_xlsx(self, subjects, param_keys, points, path):
        try:
            from openpyxl import Workbook
            from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
            from openpyxl.utils import get_column_letter
        except ImportError:
            messagebox.showerror("Нет openpyxl",
                                 "Для экспорта в Excel установите пакет:\n"
                                 "pip install openpyxl")
            return
        fs, conf = self.get_fs(), self.get_conf()
        label_of = {k: lbl for k, lbl, u, g in PARAM_SPEC}
        unit_of = {k: u for k, lbl, u, g in PARAM_SPEC}

        # список колонок данных: (группа, параметр, точка, подпись глаз, ключ теста)
        columns = []
        for gname, subcols in CMP_GROUPS:
            for pk in param_keys:
                for pt in points:
                    for eye, tkey in subcols:
                        columns.append((gname, pk, pt, eye, tkey))
        if not columns:
            return

        # кэш расчёта по (пациент, точка, тест)
        cache = {}

        def get_val(subj, pt, tkey, pk):
            key = (subj, pt, tkey)
            if key not in cache:
                fp = self.db.get(subj, {}).get(pt, {}).get(tkey)
                if not fp:
                    cache[key] = None
                else:
                    x, y = load_xy(fp)
                    cache[key] = (compute_params(x, y, fs, conf)[0]
                                  if len(x) >= 2 else None)
            params = cache[key]
            if not params:
                return None
            v = params.get(pk)
            if isinstance(v, float) and np.isnan(v):
                return None
            return round(v, 4) if isinstance(v, float) else v

        wb = Workbook(); ws = wb.active; ws.title = "Сравнение"
        C0 = 2  # первая колонка данных (A — ФИО)

        # ФИО в первом столбце, шапка объединена по 4 строкам
        ws.cell(1, 1, "ФИО")
        ws.merge_cells(start_row=1, start_column=1, end_row=4, end_column=1)

        def runs(keyf):
            res, i = [], 0
            while i < len(columns):
                j = i
                while j < len(columns) and keyf(columns[j]) == keyf(columns[i]):
                    j += 1
                res.append((i, j - 1, keyf(columns[i]))); i = j
            return res

        # строка 1 — блоки тестов
        for s, e, g in runs(lambda c: c[0]):
            ws.cell(1, C0 + s, g)
            if e > s:
                ws.merge_cells(start_row=1, start_column=C0 + s, end_row=1, end_column=C0 + e)
        # строка 2 — параметры
        for s, e, key in runs(lambda c: (c[0], c[1])):
            pk = key[1]
            txt = label_of.get(pk, pk) + (f", {unit_of[pk]}" if unit_of.get(pk) else "")
            ws.cell(2, C0 + s, txt)
            if e > s:
                ws.merge_cells(start_row=2, start_column=C0 + s, end_row=2, end_column=C0 + e)
        # строка 3 — точки
        for s, e, key in runs(lambda c: (c[0], c[1], c[2])):
            ws.cell(3, C0 + s, f"{key[2]} ДТ")
            if e > s:
                ws.merge_cells(start_row=3, start_column=C0 + s, end_row=3, end_column=C0 + e)
        # строка 4 — ГО/ГЗ (у мишени деления нет -> объединяем точку по вертикали)
        for i, c in enumerate(columns):
            if c[3]:
                ws.cell(4, C0 + i, c[3])
            else:
                ws.merge_cells(start_row=3, start_column=C0 + i, end_row=4, end_column=C0 + i)

        # данные: строки — пациенты
        for ri, subj in enumerate(subjects):
            r = 5 + ri
            ws.cell(r, 1, subj)
            for i, (g, pk, pt, eye, tkey) in enumerate(columns):
                ws.cell(r, C0 + i, get_val(subj, pt, tkey, pk))

        # ---- оформление ----
        thin = Side(style="thin", color="AAAAAA")
        border = Border(left=thin, right=thin, top=thin, bottom=thin)
        head_fill = [PatternFill("solid", fgColor="C9D8EA"),   # блок
                     PatternFill("solid", fgColor="DDE6F0"),   # параметр
                     PatternFill("solid", fgColor="EAF0F7"),   # точка
                     PatternFill("solid", fgColor="F2F6FB")]   # ГО/ГЗ
        bold = Font(name="Arial", bold=True, size=9)
        normal = Font(name="Arial", size=9)
        center = Alignment(horizontal="center", vertical="center", wrap_text=True)

        n_cols = C0 + len(columns) - 1
        n_rows = 4 + len(subjects)
        for rr in range(1, n_rows + 1):
            for cc in range(1, n_cols + 1):
                cell = ws.cell(rr, cc)
                cell.border = border
                if rr <= 4:
                    cell.font = bold
                    cell.alignment = center
                    cell.fill = head_fill[min(rr - 1, 3)]
                else:
                    cell.font = normal
                    if cc == 1:
                        cell.alignment = Alignment(horizontal="left", vertical="center")
                    else:
                        cell.alignment = Alignment(horizontal="center", vertical="center")

        ws.freeze_panes = "B5"
        ws.column_dimensions["A"].width = 26
        for i in range(len(columns)):
            ws.column_dimensions[get_column_letter(C0 + i)].width = 9.5
        for rr in range(1, 5):
            ws.row_dimensions[rr].height = 30

        try:
            wb.save(path)
        except Exception as ex:
            messagebox.showerror("Ошибка записи", str(ex))
            return
        messagebox.showinfo("Готово",
                            f"Таблица сравнения сохранена.\n"
                            f"Пациентов: {len(subjects)}, столбцов данных: {len(columns)}\n{path}")
        self._set_status(f"Таблица сравнения: {len(subjects)} пациентов, "
                         f"{len(columns)} столбцов -> {os.path.basename(path)}")


def main():
    app = StabiloApp()
    app.mainloop()


if __name__ == "__main__":
    main()
