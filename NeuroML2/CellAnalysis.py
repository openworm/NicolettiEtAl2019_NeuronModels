from pyneuroml import pynml
from pyneuroml.utils.info import summary


class CellAnalysis:
    def print_(self, msg):
        print(f"CellAnalysis> {msg}")

    def __init__(self, nml_cell_file, cell_id=None):

        self.nml_doc = pynml.read_neuroml2_file(nml_cell_file)

        if cell_id is None:
            if len(self.nml_doc.cells) == 0:
                raise ValueError("No cells found in the NeuroML file!")
            if len(self.nml_doc.cells) > 1:
                self.print_(
                    "Warning: Multiple cells found in the NeuroML file. Please specify a cell ID."
                )
                raise ValueError("Multiple cells found in the NeuroML file!")
            self.cell = self.nml_doc.cells[0]
        else:
            self.cell = [c for c in self.nml_doc.cells if c.id == cell_id][0]

    def print_info(self):
        summary(self.nml_doc)


if __name__ == "__main__":
    import sys

    if len(sys.argv) != 2:
        print("Usage: python CellAnalysis.py <neuroml_file>")
        sys.exit(1)

    neuroml_file = sys.argv[1]
    analysis = CellAnalysis(neuroml_file)
    analysis.print_info()
