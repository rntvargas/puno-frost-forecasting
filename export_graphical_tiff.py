"""Rasterize the reproducible vector graphical abstract at 600 dots per inch."""
import argparse
from PIL import Image
from pathlib import Path
import pypdfium2 as pdfium

if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    folder=parser.parse_args().folder
    with pdfium.PdfDocument(str(folder/"graphical_abstract.pdf")) as doc:
        image=doc[0].render(scale=600/72).to_pil().convert("RGB")
    image = image.resize((1181, 1417), Image.Resampling.LANCZOS)
    image.save(folder/"graphical_abstract.tif",compression="tiff_lzw",dpi=(600,600))

