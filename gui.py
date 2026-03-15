import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
import threading
import os
from pathlib import Path


class GOFetcherGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("GO Annotation Fetcher")
        self.root.geometry("880x780")
        self.root.resizable(True, True)
        self._build_ui()

    def _build_ui(self):
        main = ttk.Frame(self.root, padding=10)
        main.pack(fill="both", expand=True)
        self._build_input_section(main)
        self._build_options_section(main)
        self._build_run_section(main)
        self._build_log_section(main)

    def _build_input_section(self, parent):
        frame = ttk.LabelFrame(parent, text="Input IDs", padding=8)
        frame.pack(fill="both", expand=True, pady=(0, 6))

        file_row = ttk.Frame(frame)
        file_row.pack(fill="x", pady=(0, 6))
        ttk.Button(file_row, text="Import from file (.txt)",
                   command=self._load_file).pack(side="left")
        self.file_label = ttk.Label(file_row, text="No file selected",
                                    foreground="gray")
        self.file_label.pack(side="left", padx=10)

        panes = ttk.Frame(frame)
        panes.pack(fill="both", expand=True)

        left = ttk.Frame(panes)
        left.pack(side="left", fill="both", expand=True, padx=(0, 6))
        ttk.Label(left, text="Or type / paste IDs (one per line):").pack(anchor="w")
        self.id_text = scrolledtext.ScrolledText(left, width=28, height=10,
                                                 font=("Courier", 10))
        self.id_text.pack(fill="both", expand=True)
        ttk.Button(left, text="Load from text box →",
                   command=self._load_from_textbox).pack(anchor="e", pady=(4, 0))

        right = ttk.Frame(panes)
        right.pack(side="left", fill="both", expand=True)
        self.id_count_label = ttk.Label(right, text="Loaded IDs (0):")
        self.id_count_label.pack(anchor="w")
        lb_frame = ttk.Frame(right)
        lb_frame.pack(fill="both", expand=True)
        sb = ttk.Scrollbar(lb_frame, orient="vertical")
        self.id_listbox = tk.Listbox(lb_frame, selectmode="extended", height=10,
                                     font=("Courier", 10), yscrollcommand=sb.set)
        sb.config(command=self.id_listbox.yview)
        self.id_listbox.pack(side="left", fill="both", expand=True)
        sb.pack(side="right", fill="y")
        ttk.Button(right, text="Clear all",
                   command=self._clear_ids).pack(anchor="e", pady=(4, 0))

    def _build_options_section(self, parent):
        frame = ttk.LabelFrame(parent, text="Options", padding=8)
        frame.pack(fill="x", pady=(0, 6))

        # PDB enrichment
        self.pdb_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(
            frame,
            text="Enable PDB GO enrichment  (accepts: 3JCM / 3JCM:B / 3JCM:B+Q12330)",
            variable=self.pdb_var
        ).pack(anchor="w")

        ttk.Separator(frame, orient="horizontal").pack(fill="x", pady=6)

        # Parent GO terms
        self.parents_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(
            frame,
            text="Fetch parent (ancestor) GO terms  — adds Term_Type column",
            variable=self.parents_var,
            command=self._on_parents_toggle
        ).pack(anchor="w")

        # Wang distance — indented, disabled until parents are ticked
        dist_row = ttk.Frame(frame)
        dist_row.pack(anchor="w", padx=(24, 0))
        self.distance_var = tk.BooleanVar(value=False)
        self.distance_cb = ttk.Checkbutton(
            dist_row,
            text="Calculate Wang DAG distance for each parent term  — adds DAG_Distance column",
            variable=self.distance_var,
            state="disabled"
        )
        self.distance_cb.pack(anchor="w")

        ttk.Separator(frame, orient="horizontal").pack(fill="x", pady=6)

        # Output directory
        out_row = ttk.Frame(frame)
        out_row.pack(fill="x")
        ttk.Label(out_row, text="Output directory:", width=18).pack(side="left")
        self.out_dir_var = tk.StringVar(value=str(Path.cwd()))
        ttk.Entry(out_row, textvariable=self.out_dir_var,
                  width=44).pack(side="left", padx=4)
        ttk.Button(out_row, text="Browse",
                   command=self._browse_output_dir).pack(side="left")

        # Output file name
        name_row = ttk.Frame(frame)
        name_row.pack(fill="x", pady=(4, 0))
        ttk.Label(name_row, text="Output base name:", width=18).pack(side="left")
        self.out_name_var = tk.StringVar(value="go_results")
        ttk.Entry(name_row, textvariable=self.out_name_var,
                  width=28).pack(side="left", padx=4)
        ttk.Label(name_row,
                  text="→  _annotations.csv  &  _summary.csv",
                  foreground="gray").pack(side="left")

    def _build_run_section(self, parent):
        frame = ttk.Frame(parent)
        frame.pack(fill="x", pady=(0, 6))
        self.run_btn = ttk.Button(frame, text="▶  Run",
                                  command=self._run, width=12)
        self.run_btn.pack(side="left")
        self.progress = ttk.Progressbar(frame, mode="indeterminate", length=240)
        self.progress.pack(side="left", padx=10)
        self.status_label = ttk.Label(frame, text="", foreground="gray")
        self.status_label.pack(side="left")

    def _build_log_section(self, parent):
        frame = ttk.LabelFrame(parent, text="Log", padding=4)
        frame.pack(fill="both", expand=True)
        self.log_text = scrolledtext.ScrolledText(
            frame, height=10, state="disabled", font=("Courier", 9)
        )
        self.log_text.pack(fill="both", expand=True)

    # --- ID management ---

    def _load_file(self):
        path = filedialog.askopenfilename(
            title="Select ID list",
            filetypes=[("Text files", "*.txt"), ("All files", "*.*")]
        )
        if not path:
            return
        self.file_label.config(text=os.path.basename(path), foreground="black")
        with open(path, "r") as f:
            ids = [line.strip() for line in f if line.strip()]
        self._add_ids(ids)

    def _load_from_textbox(self):
        content = self.id_text.get("1.0", "end").strip()
        ids = [line.strip() for line in content.splitlines() if line.strip()]
        if ids:
            self._add_ids(ids)

    def _add_ids(self, ids):
        existing = set(self.id_listbox.get(0, "end"))
        for id_ in ids:
            if id_ not in existing:
                self.id_listbox.insert("end", id_)
                existing.add(id_)
        self._update_count()

    def _clear_ids(self):
        self.id_listbox.delete(0, "end")
        self.id_text.delete("1.0", "end")
        self.file_label.config(text="No file selected", foreground="gray")
        self._update_count()

    def _update_count(self):
        n = self.id_listbox.size()
        self.id_count_label.config(text=f"Loaded IDs ({n}):")

    # --- Options ---

    def _on_parents_toggle(self):
        if self.parents_var.get():
            self.distance_cb.config(state="normal")
        else:
            self.distance_var.set(False)
            self.distance_cb.config(state="disabled")

    def _browse_output_dir(self):
        path = filedialog.askdirectory(title="Select output directory")
        if path:
            self.out_dir_var.set(path)

    # --- Run ---

    def _log(self, msg):
        self.log_text.config(state="normal")
        self.log_text.insert("end", msg + "\n")
        self.log_text.see("end")
        self.log_text.config(state="disabled")
        self.root.update_idletasks()

    def _run(self):
        ids = list(self.id_listbox.get(0, "end"))
        if not ids:
            messagebox.showwarning("No IDs",
                                   "Please load at least one ID before running.")
            return

        out_dir          = self.out_dir_var.get().strip()
        out_name         = self.out_name_var.get().strip() or "go_results"
        pdb_enrichment   = self.pdb_var.get()
        fetch_parents    = self.parents_var.get()
        compute_distance = self.distance_var.get()

        self.run_btn.config(state="disabled")
        self.progress.start()
        self.status_label.config(text="Running...")
        self._log("=" * 52)
        self._log(f"Starting  |  {len(ids)} ID(s)")
        self._log(f"PDB enrichment  : {pdb_enrichment}")
        self._log(f"Fetch parents   : {fetch_parents}")
        self._log(f"Compute distance: {compute_distance}")
        self._log("=" * 52)

        threading.Thread(
            target=self._run_worker,
            args=(ids, pdb_enrichment, fetch_parents, compute_distance,
                  out_dir, out_name),
            daemon=True
        ).start()

    def _run_worker(self, ids, pdb_enrichment, fetch_parents,
                    compute_distance, out_dir, out_name):
        from core import process_protein_list
        try:
            annotations_df, summary_df = process_protein_list(
                ids,
                pdb_enrichment=pdb_enrichment,
                fetch_parents=fetch_parents,
                compute_distance=compute_distance,
                progress_callback=self._log
            )

            if annotations_df.empty:
                self._log("[!] No annotations retrieved.")
                return

            out_path = Path(out_dir)
            out_path.mkdir(parents=True, exist_ok=True)
            ann_path = out_path / f"{out_name}_annotations.csv"
            sum_path = out_path / f"{out_name}_summary.csv"

            annotations_df.to_csv(ann_path, index=False)
            summary_df.to_csv(sum_path, index=False)

            self._log(f"\nSaved annotations : {ann_path}")
            self._log(f"Saved summary     : {sum_path}")
            self._log(f"\nSummary:\n{summary_df.to_string(index=False)}")

            self.root.after(0, lambda: messagebox.showinfo(
                "Complete",
                f"Results saved:\n\n{ann_path}\n{sum_path}"
            ))
        except Exception as e:
            self._log(f"[ERROR] {e}")
        finally:
            self.root.after(0, self._run_done)

    def _run_done(self):
        self.progress.stop()
        self.run_btn.config(state="normal")
        self.status_label.config(text="Done.")


def main():
    root = tk.Tk()
    GOFetcherGUI(root)
    root.mainloop()


if __name__ == "__main__":
    main()
