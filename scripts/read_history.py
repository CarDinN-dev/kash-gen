"""Extract local clinical-history evidence with source locations for the chat intake gate."""

import argparse
import json
import sys
from datetime import date, time, timedelta
from pathlib import Path
from xml.etree.ElementTree import ParseError
from zipfile import BadZipFile, ZipFile

FORMATS = {".txt", ".pdf", ".xlsx"}
REUPLOAD = "Have you uploaded the right files?"
MAX_FILE_BYTES = 20 * 1024 * 1024
MAX_TEXT_CHARS = 250_000


class IntakeError(ValueError):
    """A reason safe to display without copying file contents into an error."""


def text_sections(path):
    data = path.read_bytes()
    encoding = "utf-16" if data.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig"
    text = data.decode(encoding)
    if any(((ord(character) < 32 and character not in "\r\n\t\f") or ord(character) == 127) for character in text):
        raise IntakeError("unreadable_file")
    return [{"text": text}]


def pdf_sections(path):
    from pypdf import PdfReader
    from pypdf.errors import PyPdfError

    try:
        with path.open("rb") as stream:
            reader = PdfReader(stream)
            if reader.is_encrypted:
                raise IntakeError("locked_pdf")
            if len(reader.pages) > 100:
                raise IntakeError("file_too_large")
            return [{"page": number, "text": page.extract_text() or ""}
                    for number, page in enumerate(reader.pages, start=1)]
    except PyPdfError:
        raise IntakeError("unreadable_pdf") from None


def excel_sections(path):
    from openpyxl import load_workbook
    from openpyxl.utils.exceptions import InvalidFileException

    try:
        with ZipFile(path) as archive:
            if sum(entry.file_size for entry in archive.infolist()) > 64 * 1024 * 1024:
                raise IntakeError("file_too_large")
        workbook = load_workbook(path, read_only=True, data_only=False, keep_links=False)
        try:
            sections = []
            for sheet in workbook.worksheets:
                if sheet.sheet_state != "visible":
                    continue
                if (sheet.max_row or 0) > 5_000 or (sheet.max_column or 0) > 250:
                    raise IntakeError("file_too_large")
                for row_number, row in enumerate(sheet.iter_rows(), start=1):
                    if row_number > 5_000 or len(row) > 250:
                        raise IntakeError("file_too_large")
                    cells = {}
                    for cell in row:
                        value = cell.value
                        if value is None or cell.data_type in {"f", "e"}:
                            continue
                        if isinstance(value, str) and not value.strip():
                            continue
                        if isinstance(value, (date, time)):
                            value = value.isoformat()
                        elif isinstance(value, timedelta):
                            value = str(value)
                        cells[cell.coordinate] = value
                    if cells:
                        sections.append({"sheet": sheet.title, "row": row_number, "cells": cells})
                    if len(sections) > 5_000:
                        raise IntakeError("file_too_large")
            return sections
        finally:
            workbook.close()
    except (BadZipFile, InvalidFileException, KeyError, ParseError):
        raise IntakeError("unreadable_excel") from None


def read_document(path):
    """Return physical sections. The agent decides which sections are clinical evidence."""
    suffix = path.suffix.lower()
    if suffix not in FORMATS:
        raise IntakeError("unsupported_format")
    try:
        if path.stat().st_size > MAX_FILE_BYTES:
            raise IntakeError("file_too_large")
        sections = {".txt": text_sections, ".pdf": pdf_sections, ".xlsx": excel_sections}[suffix](path)
    except (OSError, UnicodeError):
        raise IntakeError("unreadable_file") from None
    text_items = [section["text"] for section in sections if "text" in section]
    if suffix == ".xlsx":
        text_items = [str(value) for section in sections for value in section["cells"].values()]
    if not any(text.strip() for text in text_items):
        raise IntakeError("no_readable_content")
    if sum(len(text) for text in text_items) > MAX_TEXT_CHARS:
        raise IntakeError("file_too_large")
    return {"file": path.name, "format": suffix[1:], "sections": sections}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    args = parser.parse_args()
    try:
        result = read_document(args.input)
    except ImportError:
        print("File reader unavailable. Use the host's file reader or paste the relevant text.", file=sys.stderr)
        return 2
    except IntakeError as exc:
        print(f"{REUPLOAD} ({exc})", file=sys.stderr)
        return 2
    except Exception:
        # Parser errors can include document contents or private local paths.
        print(f"{REUPLOAD} (unreadable_file)", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
