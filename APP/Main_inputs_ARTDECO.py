"""Calendario de observaciones y preparación reproducible de casos ARTDECO."""
import json
import os
from pathlib import Path
from queue import Empty, SimpleQueue
from threading import Lock, Thread
import tkinter as tk
from tkinter import ttk
from tkinter.scrolledtext import ScrolledText

from PIL import Image, ImageTk
from tkcalendar import Calendar

from access_dialog import SERVICES, install_access_menu
import cams
import earthdata_credentials as earthdata
import execute_ARTDECO as runner
import radiosoun
import source_calendar as sc

# netCDF4 no admite lecturas concurrentes en todas las distribuciones.
netcdf_lock = Lock()


def build_scene_code(bool_cld, bool_aer):
    if bool_cld and bool_aer:
        return "GAC"
    return "CLD" if bool_cld else "AER" if bool_aer else "GAS"


def background(root, work, done):
    """Entregar resultados en el hilo de Tk, incluso si falla un proveedor."""
    replies = SimpleQueue()

    def worker():
        try:
            replies.put((work(), None))
        except Exception as exc:
            replies.put((None, exc))

    def poll():
        try:
            result, error = replies.get_nowait()
        except Empty:
            root.after(100, poll)
        else:
            done(result, error)

    Thread(target=worker, daemon=True).start()
    root.after(100, poll)


def used_sources(report):
    """Nombres reales después de validar; nunca deducirlos de un catálogo."""
    src = report["sources"]
    atm = src["atmosphere"]
    surface = src["surface"]
    noaa = surface["NOAA20"]
    used = {
        sc.UPC: sc.Entry("Respaldo" if atm["kind"] == "standard" else "Usado", Path(atm["source"]).name),
        sc.CAMS: sc.Entry("Respaldo" if atm["ozone"] == sc.STANDARD_PROFILE else "Usado", Path(atm["ozone"]).name),
        sc.CERES: sc.Entry("Usado", noaa["original_file"]) if noaa.get("observed_utc")
        else sc.Entry("Respaldo", "surface.py · 301,15 K / albedo LW 0,0157"),
    }
    band = report["band"]
    if band == "SW":
        used[sc.ALBEDO] = sc.Entry("Usado", Path(surface["AERONET_surface"]["source"]).name)
    if report["requirements"]["aerosol"]:
        aer = src["aerosol"]
        key = sc.AER_SW if band == "SW" else sc.AER_LW
        used[key] = sc.Entry("Usado", Path(aer["aeronet_file"]).name)
        used[sc.MPL] = (sc.Entry("Respaldo", aer["profile_fallback"]) if aer.get("profile_fallback")
                        else sc.Entry("Usado", Path(aer["mplnet_file"]).name))
        if band == "LW":
            used[sc.OPT] = sc.Entry("Usado", "opt_aerosol_lw.dat")
    if report["requirements"]["cloud"]:
        used[sc.CLOUD] = sc.Entry("Usado", Path(src["cloud"]["source"]).name)
    return used


class App:
    def __init__(self, root):
        self.root = root
        root.title("ARTDECO · Barcelona")
        root.minsize(945, 685)
        root.geometry("1070x765")
        # La interfaz no hereda cuentas de la consola ni de otra sesión.
        earthdata.set_session()
        radiosoun.set_session()
        cams.set_session()
        self.menu = install_access_menu(root)
        self.generation = 0
        self.busy = False
        self.actual = {}
        self.data = {}
        self.pending = set()
        self.errors = set()
        self.refresh_timer = None
        self.flags = {k: tk.BooleanVar(value=k in ("SW", "LW")) for k in ("CLD", "AER", "SW", "LW")}
        page = ttk.Frame(root, padding=14)
        page.pack(fill="both", expand=True)
        page.columnconfigure(1, weight=1)
        page.rowconfigure(4, weight=1)
        banner = tk.Frame(page, bg="#143653")
        banner.grid(row=0, columnspan=2, sticky="ew", pady=(0, 10))
        tk.Label(banner, text="ARTDECO   /   Barcelona", bg="#143653", fg="white",
                 font=("Segoe UI", 16, "bold"), padx=15, pady=10).pack(side="left")
        tk.Label(banner, text="41,38° N    2,11° E     ·     12:00 UTC", bg="#143653",
                 fg="#dbedf6", padx=12).pack(side="left")
        logo = runner.APP_ROOT / "EETAC.png"
        if logo.is_file():
            image = Image.open(logo)
            image.thumbnail((105, 50))
            self.logo = ImageTk.PhotoImage(image)
            tk.Label(banner, image=self.logo, bg="white", bd=0).pack(side="right")

        left = ttk.Frame(page)
        left.grid(row=1, column=0, sticky="new", padx=(0, 14))
        self.filter = ttk.Combobox(left, values=sc.SOURCES, state="readonly", width=28)
        self.filter.set(sc.MPL)
        self.filter.pack(fill="x", pady=(0, 6))
        self.filter.bind("<<ComboboxSelected>>", self.paint)
        self.calendar = Calendar(left, selectmode="day", date_pattern="yyyy-mm-dd",
                                 showweeknumbers=False, firstweekday="monday", locale="es_ES",
                                 font=("Segoe UI", 10), selectbackground="#153f69")
        self.calendar.pack(fill="x")
        self.calendar.tag_config("local", background="#bcead3", foreground="#134934")
        self.calendar.tag_config("remote", background="#c6defa", foreground="#153f69")
        self.calendar.bind("<<CalendarSelected>>", self.changed)
        self.calendar.bind("<<CalendarMonthChanged>>", self.schedule)
        ttk.Label(left, text="Verde: local    ·    Azul: en línea", anchor="center").pack(fill="x", pady=5)
        self.refresh = ttk.Button(left, text="Actualizar fuentes", command=lambda: self.load(True))
        self.refresh.pack(fill="x")

        right = ttk.Frame(page)
        right.grid(row=1, column=1, sticky="nsew")
        self.heading = ttk.Label(right, font=("Segoe UI", 12, "bold"))
        self.heading.pack(anchor="w", pady=(0, 6))
        self.table = ttk.Treeview(right, columns=("source", "state", "detail"), show="headings", height=9)
        for key, title, size in (("source", "Fuente", 169), ("state", "Estado", 108),
                                 ("detail", "Observación, archivo o sustitución", 340)):
            self.table.heading(key, text=title, anchor="w")
            self.table.column(key, width=size, minwidth=80, stretch=key == "detail")
        for tag, color in {"Local": "#106348", "Usado": "#106348", "Catálogo": "#155992",
                           "En línea": "#155992", "Respaldo": "#955500", "Inválido": "#ab2537",
                           "Falta": "#ab2537", "Sin datos": "#ab2537", "Sin verificar": "#795734",
                           "No aplica": "#737a83"}.items():
            self.table.tag_configure(tag, foreground=color)
        self.table.pack(fill="both", expand=True)
        self.table.bind("<<TreeviewSelect>>", self.detail)
        self.note = ttk.Label(right, wraplength=600, foreground="#395470")
        self.note.pack(anchor="w", pady=(5, 0))

        controls = ttk.Frame(page)
        controls.grid(row=2, columnspan=2, sticky="ew", pady=12)
        self.toggles = []
        for key, label in (("CLD", "Cirros"), ("AER", "Aerosoles"), ("SW", "SW"), ("LW", "LW")):
            button = ttk.Checkbutton(controls, text=label, variable=self.flags[key], command=self.changed)
            button.pack(side="left", padx=(0, 13))
            self.toggles.append(button)
        self.submit = ttk.Button(controls, text="Preparar plantillas", command=self.prepare)
        self.submit.pack(side="left", padx=8)
        self.buttons = ttk.Frame(controls)
        self.buttons.pack(side="left")
        self.result_paths = {}
        self.progress = ttk.Label(page, text="Elige una fecha. Sin cirros ni aerosoles se prepara GAS.")
        self.progress.grid(row=3, columnspan=2, sticky="w", pady=(0, 5))
        self.log = ScrolledText(page, height=8, width=80, wrap="word", font=("Consolas", 10), state="disabled")
        self.log.grid(row=4, columnspan=2, sticky="nsew")
        root.bind("<<AccessChanged>>", self.schedule)
        self.schedule()

    def write(self, text):
        self.log.configure(state="normal")
        self.log.insert("end", text + "\n")
        self.log.see("end")
        self.log.configure(state="disabled")

    def selection(self):
        scene = build_scene_code(self.flags["CLD"].get(), self.flags["AER"].get())
        bands = [b for b in ("SW", "LW") if self.flags[b].get()]
        return self.calendar.selection_get(), scene, bands

    def changed(self, event=None):
        self.actual.clear()
        self.result_paths.clear()
        for button in self.buttons.winfo_children():
            button.destroy()
        self.progress.configure(text="Sin cirros ni aerosoles: GAS. La preparación confirma las fuentes y los archivos utilizados.")
        self.paint()

    def schedule(self, event=None):
        month, year = self.calendar.get_displayed_month()
        selected = self.calendar.selection_get()
        if selected and (selected.month, selected.year) != (month, year):
            days = sc.month_days(year, month)
            self.calendar.selection_set(days[min(selected.day, len(days)) - 1])
        self.generation += 1
        self.data = {}
        self.pending = set(sc.SOURCES)
        self.errors = set()
        self.changed()
        if self.refresh_timer:
            self.root.after_cancel(self.refresh_timer)
        self.refresh_timer = self.root.after(300, self.load)

    def load(self, refresh=False):
        if self.refresh_timer:
            self.root.after_cancel(self.refresh_timer)
            self.refresh_timer = None
        self.generation += 1
        generation = self.generation
        month, year = self.calendar.get_displayed_month()
        days = sc.month_days(year, month)
        self.data, self.errors, self.pending = {}, set(), set(sc.SOURCES)
        self.changed()

        def local():
            with netcdf_lock:
                return sc.local_calendar(runner.INPUTS_ROOT, days)

        def loaded(result, error):
            if generation != self.generation:
                return
            self.pending.clear()
            if error:
                self.errors.update(sc.SOURCES)
                self.write(f"Archivos locales: {error}")
            else:
                self.data, self.errors = result
            login = radiosoun.get_login()
            if login:
                self.query(generation, (sc.UPC,), lambda: {sc.UPC: sc.upc_calendar(days, login)})
            if not os.getenv("ARTDECO_CAMS_FILE"):
                self.query(generation, (sc.CAMS,), lambda: {sc.CAMS: sc.cams_calendar(days)})
            self.query(generation, (sc.CERES,), lambda: {sc.CERES: sc.ceres_calendar(days)})
            if not os.getenv("ARTDECO_MPLNET_FILE"):
                self.query(generation, (sc.MPL,), lambda: {sc.MPL: sc.mpl_calendar(days, refresh)})
            if not os.getenv("ARTDECO_AERONET_FILE"):
                self.query(generation, sc.AERONET, lambda: sc.online_aeronet(days))
            self.paint()

        background(self.root, local, loaded)

    def query(self, generation, keys, work):
        self.pending.update(keys)

        def complete(result, error):
            if generation != self.generation:
                return
            self.pending.difference_update(keys)
            if error:
                self.errors.update(keys)
                self.write(f"{keys[0]} · consulta no confirmada ({type(error).__name__}).")
            else:
                for key in keys:
                    local = self.data.get(key, {})
                    if key == sc.CAMS and cams.access_key():
                        local = {day: entry for day, entry in local.items()
                                 if day not in result[key] or sc.prefer_local_cams(entry, result[key][day])}
                    self.data[key] = {**result[key], **local}
            self.paint()

        background(self.root, work, complete)

    def detail(self, event):
        selected = self.table.selection()
        if selected:
            self.filter.set(selected[0])
            self.highlight()
            self.note.configure(text=self.table.item(selected[0], "values")[2])

    def highlight(self):
        key = self.filter.get()
        self.calendar.calevent_remove("all")
        for day, entry in self.data.get(key, {}).items():
            if entry.status != "Inválido":
                self.calendar.calevent_create(day, f"{key}: {entry.detail}",
                                             "local" if entry.status == "Local" else "remote")

    def paint(self, event=None):
        day, scene, bands = self.selection()
        if not day:
            return
        self.highlight()
        self.heading.configure(text=f"{day:%d/%m/%Y}   ·   {scene}   {' + '.join(bands)}   ·   12 UTC")
        rows = sc.legend(day, self.data, self.pending, self.errors, radiosoun.get_login(), earthdata.enabled())
        rows.update(self.actual)
        required = {sc.UPC, sc.CAMS, sc.CERES}
        if "SW" in bands:
            required.add(sc.ALBEDO)
        if scene in ("CLD", "GAC"):
            required.add(sc.CLOUD)
        if scene in ("AER", "GAC"):
            required.add(sc.MPL)
            if "SW" in bands:
                required.add(sc.AER_SW)
            if "LW" in bands:
                required.update((sc.AER_LW, sc.OPT))
        for key, row in rows.items():
            state = row.status if key in required else "No aplica"
            detail = row.detail if key in required else f"{row.status} · {row.detail}"
            if not self.table.exists(key):
                self.table.insert("", "end", iid=key)
            self.table.item(key, values=(key, state, detail), tags=(state,))
        self.note.configure(text="Selecciona una fila para ver sus fechas. Para descargar, usa Acceso UPC, CAMS o CERES."
                            if not self.pending else "Consultando fuentes… Los días sin marcar aún no son definitivos.")

    def lock(self, busy):
        self.busy = busy
        state = "disabled" if busy else "normal"
        for widget in [self.submit, self.refresh, self.calendar, *self.toggles, *self.buttons.winfo_children()]:
            widget.configure(state=state)
        for i in range(len(SERVICES)):
            self.menu.entryconfigure(i, state=state)

    def prepare(self):
        day, scene, bands = self.selection()
        if not day or not bands:
            self.progress.configure(text="Selecciona una fecha y al menos una banda.")
            return
        self.changed()
        self.lock(True)
        self.progress.configure(text=f"Preparando {scene} · {day:%d/%m/%Y} · {' + '.join(bands)}…")
        if cams.access_key() and self.data.get(sc.CAMS, {}).get(day, sc.Entry("", "")).status == "Catálogo":
            self.write("CAMS · La primera descarga mensual puede tardar varios minutos y necesita unos 10 GB libres.")
        self.run(scene, day.strftime("%Y%m%d12"), bands)

    def copy_results_path(self, band):
        self.root.clipboard_clear()
        self.root.clipboard_append(self.result_paths[band])
        self.progress.configure(text=f"Ruta {band} copiada. Pégala en la barra de direcciones del explorador de archivos.")

    def run(self, scene, stamp, bands, replay=None):
        band = bands[0]
        if replay:
            self.lock(True)
            self.progress.configure(text=f"Ejecutando ARTDECO {scene} {band}…")

        def work():
            with netcdf_lock:
                manifest = runner.run_one(scene, band, stamp, prepare=not replay, validate_only=not replay, replay=replay)
            return manifest, json.loads(manifest.read_text(encoding="utf-8"))

        def complete(result, error):
            if error:
                self.write(f"{scene} {band} · {error}")
            else:
                manifest, report = result
                self.write(f"{scene} {band} · {report['status']} · {runner.host_output_path(manifest)}")
                for message in report["errors"] + report["fallbacks"] + report["warnings"]:
                    self.write("  " + message)
                if report["status"] == "READY":
                    cfg = manifest.parent / "inputs" / scene / band / f"{band}_{stamp}" / "config"
                    self.actual.update(used_sources(report))
                    self.write("  Plantillas: " + runner.host_output_path(cfg))
                    self.write("  " + ", ".join(sorted(report["inputs"])))
                    ttk.Button(self.buttons, text=f"Ejecutar {band}", state="disabled",
                               command=lambda: self.run(scene, stamp, [band], cfg)).pack(side="left", padx=5)
                elif report["status"].startswith("SUCCESS"):
                    if report.get("flux_W_m2"):
                        self.write(f"  Flujos W/m²: {report['flux_W_m2']}")
                    if band not in self.result_paths:
                        ttk.Button(self.buttons, text=f"Copiar ruta {band}",
                                   command=lambda: self.copy_results_path(band)).pack(side="left", padx=5)
                    self.result_paths[band] = runner.host_output_path(manifest.parent / "results")
                    self.write(f"  Resultados {band}: {self.result_paths[band]}")
            self.paint()
            if len(bands) > 1:
                self.run(scene, stamp, bands[1:])
            else:
                self.lock(False)
                self.progress.configure(text="Consulta el registro. Solo se habilita la ejecución de bandas validadas.")

        background(self.root, work, complete)


if __name__ == "__main__":
    root = tk.Tk()
    app = App(root)
    root.mainloop()
