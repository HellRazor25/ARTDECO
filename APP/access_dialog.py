"""Acceso temporal a las observaciones de CERES y a los radiosondeos UPC."""
from queue import Empty, SimpleQueue
from threading import Thread
import tkinter as tk
from tkinter import ttk

import earthdata_credentials as earthdata
import radiosoun


def install_access_menu(root):
    menu = tk.Menu(root, tearoff=False)
    for service in ("CERES", "UPC"):
        menu.add_command(
            label=f"Acceso {service}",
            command=lambda name=service: AccessDialog(root, menu, name),
        )
    root.configure(menu=menu)
    return menu


class AccessDialog(tk.Toplevel):
    def __init__(self, root, menu, service):
        super().__init__(root)
        self.service = service
        self.menu = menu
        self.backend = earthdata if service == "CERES" else radiosoun
        self.title(f"Acceso {service}")
        self.transient(root)
        self.resizable(False, False)
        self.bind("<Escape>", lambda event: self.destroy())
        self.bind("<Return>", lambda event: self.check.invoke())

        frame = ttk.Frame(self, padding=18)
        frame.pack()
        title = "NASA Earthdata · CERES / NOAA-20" if service == "CERES" else "UPC · Radiosondeos"
        ttk.Label(frame, text=title).grid(row=0, columnspan=3, sticky="w", pady=(0, 12))
        ttk.Label(frame, text="Usuario").grid(row=1, column=0, sticky="w")
        ttk.Label(frame, text="Contraseña").grid(row=2, column=0, sticky="w")
        self.user = ttk.Entry(frame, width=32)
        self.password = ttk.Entry(frame, show="*", width=32)
        self.user.grid(row=1, column=1, columnspan=2, sticky="ew", pady=4)
        self.password.grid(row=2, column=1, columnspan=2, sticky="ew", pady=4)
        self.status = ttk.Label(frame, wraplength=355, justify="left")
        self.status.grid(row=3, columnspan=3, sticky="w", pady=12)
        self.check = ttk.Button(frame, text="Comprobar acceso", command=self.verify)
        self.check.grid(row=4, column=0)
        self.logout = ttk.Button(frame, text="Cerrar sesión", command=self.sign_out)
        self.logout.grid(row=4, column=1, padx=8)
        ttk.Button(frame, text="Cerrar", command=self.destroy).grid(row=4, column=2)
        self.status.configure(text="El acceso se usará solo durante esta sesión.")
        try:
            active = earthdata.enabled() if service == "CERES" else radiosoun.get_login()
            if active:
                self.status.configure(text="Acceso configurado. Puedes cambiar de cuenta o cerrar sesión.")
            else:
                self.logout.state(["disabled"])
        except ValueError as exc:
            self.status.configure(text=str(exc))
        self.grab_set()
        self.user.focus_set()

    def update_menu(self, active):
        label = f"Acceso {self.service}" + (" ✓" if active else "")
        self.menu.entryconfigure(0 if self.service == "CERES" else 1, label=label)
        self.master.event_generate("<<AccessChanged>>", when="tail")

    def sign_out(self):
        self.backend.set_session()
        self.update_menu(False)
        self.user.delete(0, tk.END)
        self.password.delete(0, tk.END)
        self.logout.state(["disabled"])
        self.status.configure(text="Sesión cerrada. Se usarán solo los datos locales de este servicio.")

    def verify(self):
        login = (self.user.get().strip(), self.password.get())
        if not all(login) or ":" in login[0]:
            self.status.configure(text="Introduce un usuario válido y la contraseña.")
            return
        self.password.delete(0, tk.END)
        logout_disabled = self.logout.instate(["disabled"])
        for widget in (self.user, self.password, self.check, self.logout):
            widget.state(["disabled"])
        self.status.configure(text="Comprobando acceso…")
        result = SimpleQueue()
        service = self.service

        def worker():
            try:
                if service == "CERES":
                    token = earthdata.request_token(*login)
                    result.put((True, "Cuenta Earthdata verificada para esta sesión.", token))
                else:
                    ok, message = radiosoun.verify_upc(*login)
                    result.put((ok, message, None))
            except RuntimeError as exc:
                result.put((False, str(exc), None))
            except Exception:
                result.put((False, "No se pudo comprobar el acceso. Revisa la conexión y los datos.", None))

        def finish():
            try:
                ok, message, token = result.get_nowait()
            except Empty:
                self.after(80, finish)
                return
            for widget in (self.user, self.password, self.check):
                widget.state(["!disabled"])
            if ok:
                if service == "CERES":
                    earthdata.set_session(login, token)
                else:
                    radiosoun.set_session(login)
                self.update_menu(True)
            if ok or not logout_disabled:
                self.logout.state(["!disabled"])
            self.status.configure(text=message)

        # Solo el hilo de Tk activa la sesión; cerrar antes cancela la aplicación del resultado.
        Thread(target=worker, daemon=True).start()
        self.after(80, finish)
