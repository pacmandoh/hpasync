#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
HPA download result verification script (concurrent + rich logging)

- Read protein_id from ./HPA_download/*/metadata.json
- Fetch https://www.proteinatlas.org/{protein_id}.xml online to verify URL sets
- Verify local PNG files existence (based on metadata.local_path)
- Print a concise summary line per protein (even if all matched, show counts)
- Optional output global stats JSON (--out)
"""

import asyncio
import aiohttp
import argparse
import json
import logging
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from collections import Counter, defaultdict
from typing import Dict, List, Set, Tuple

from rich.progress import (
    Progress, SpinnerColumn, BarColumn, TextColumn,
    TimeElapsedColumn, TaskProgressColumn
)
from rich.logging import RichHandler
from rich.table import Table
from rich.console import Console

BASE_URL = "https://www.proteinatlas.org/"
console = Console()

def setup_logging(debug: bool = False):
    """
    Configure logging with RichHandler. Enable DEBUG level if debug=True.

    Args:
        debug (bool): If True, set logging level to DEBUG, else INFO.
    """
    logging.basicConfig(
        level=logging.DEBUG if debug else logging.INFO,
        format="%(message)s",
        handlers=[RichHandler(rich_tracebacks=True, show_path=False, markup=True)]
    )

async def fetch_xml(session: aiohttp.ClientSession, protein_id: str, retries: int = 3) -> str:
    """
    Fetch XML data for a given protein_id from the HPA website with retries.

    Args:
        session (aiohttp.ClientSession): HTTP session for requests.
        protein_id (str): Protein identifier to fetch XML for.
        retries (int): Number of retry attempts on failure.

    Returns:
        str: The fetched XML content as text.

    Raises:
        RuntimeError: If all retry attempts fail.
    """
    url = f"{BASE_URL}{protein_id}.xml"
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            async with session.get(url, timeout=aiohttp.ClientTimeout(total=60)) as resp:
                resp.raise_for_status()
                text = await resp.text()
                logging.debug(f"[XML] Fetch success: {url}")
                return text
        except Exception as e:
            last_err = e
            logging.warning(f"[XML] Attempt {attempt}/{retries} failed: {url} -> {e}")
            await asyncio.sleep(0.8 * attempt)
    raise RuntimeError(f"Failed to fetch XML: {url} -> {last_err}")

COLOR_RE = re.compile(r"(?:_cr[0-9a-f]+)?_([a-z]+)\.jpg$", re.IGNORECASE)

def extract_color_from_url(url: str) -> str:
    """
    Extract the color channel name from a given image URL.

    Args:
        url (str): Image URL string.

    Returns:
        str: Extracted color channel in lowercase, or empty string if none found.
    """
    m = COLOR_RE.search(url)
    return (m.group(1).lower() if m else "").strip()

def to_single_channel_url(multi_url: str, color: str) -> str:
    """
    Convert a multi-channel image URL to a single-channel image URL for the given color.

    Args:
        multi_url (str): Original multi-channel image URL.
        color (str): Color channel to extract (e.g., 'red', 'green', 'blue').

    Returns:
        str: Modified URL with single color channel.
    """
    pat = re.compile(r"(_cr[0-9a-f]+)?_blue_red_green\.jpg$", re.IGNORECASE)
    if pat.search(multi_url):
        return pat.sub(lambda m: (m.group(1) or "") + f"_{color}.jpg", multi_url)

    pat2 = re.compile(r"(_cr[0-9a-f]+)?_[a-z]+\.jpg$", re.IGNORECASE)
    if pat2.search(multi_url):
        return pat2.sub(lambda m: (m.group(1) or "") + f"_{color}.jpg", multi_url)

    return multi_url

def parse_xml_for_urls(xml_str: str) -> Tuple[Set[str], Counter]:
    """
    Parse the XML string to extract image URLs and count color channels.

    Args:
        xml_str (str): XML content as string.

    Returns:
        Tuple[Set[str], Counter]: A set of single-channel image URLs and a Counter of color channels.
    """
    urls: Set[str] = set()
    channel_counter: Counter = Counter()

    try:
        root = ET.fromstring(xml_str)
    except Exception as e:
        logging.error(f"XML parse failed: {e}")
        return urls, channel_counter

    for entry in root.findall("entry"):
        for antibody in entry.findall("antibody"):
            for cell_expression in antibody.findall("cellExpression"):
                if (cell_expression.get("technology") or "").upper() != "ICC/IF":
                    continue
                for subassay in cell_expression.findall("subAssay"):
                    for data in subassay.findall("data"):
                        for assay_image in data.findall("assayImage"):
                            for image in assay_image.findall("image"):
                                url_elem = image.find("imageUrl")
                                if url_elem is None or not (url_elem.text or "").strip():
                                    continue
                                multi_url = (url_elem.text or "").strip()

                                colors = []
                                for ch in image.findall("channel"):
                                    c = (ch.get("color") or "").strip().lower()
                                    if c:
                                        colors.append(c)

                                logging.debug(f"Parsed image URL: {multi_url}, channels: {colors}")

                                for c in colors:
                                    c_clean = c.strip().lower()
                                    if c_clean:
                                        single = to_single_channel_url(multi_url, c_clean)
                                        urls.add(single)
                                        channel_counter[c_clean] += 1

    return urls, channel_counter

def gather_meta_urls_and_files(meta: dict, protein_dir: Path) -> Tuple[Set[str], Counter, int, int]:
    """
    Collect image URLs and local file existence info from metadata.

    Args:
        meta (dict): Metadata dictionary loaded from JSON.
        protein_dir (Path): Directory path of the protein data.

    Returns:
        Tuple[Set[str], Counter, int, int]: Set of URLs, color channel counts, files found count, and files expected count.
    """
    meta_urls: Set[str] = set()
    color_counter: Counter = Counter()
    files_found = 0
    files_expected = 0

    for ab in meta.get("antibodies", []):
        for cl in ab.get("cell_lines", []):
            for img in cl.get("images", []):
                for ch in img.get("channels", []):
                    url = (ch.get("url") or "").strip()
                    if not url:
                        continue
                    meta_urls.add(url)
                    color = (ch.get("name") or "").strip().lower()
                    if color:
                        color_counter[color] += 1

                    local_rel = ch.get("local_path") or ""
                    if local_rel:
                        local_path = (protein_dir / local_rel).resolve()
                        files_expected += 1
                        if local_path.exists():
                            files_found += 1
                        else:
                            logging.debug(f"[Missing file] {local_rel} -> {local_path}")

    return meta_urls, color_counter, files_found, files_expected

async def verify_protein(session: aiohttp.ClientSession, metadata_path: Path) -> Dict:
    """
    Verify a single protein's data by comparing XML URLs, metadata URLs, and local files.

    Args:
        session (aiohttp.ClientSession): HTTP session for fetching XML.
        metadata_path (Path): Path to the metadata.json file.

    Returns:
        Dict: Verification results including counts and status.
    """
    protein_dir = metadata_path.parent
    try:
        meta = json.loads(metadata_path.read_text(encoding="utf-8"))
    except Exception as e:
        logging.error(f"[Read failed] {metadata_path.relative_to(Path.cwd())}: {e}")
        return {"protein_id": str(metadata_path.parent.name), "ok": False, "error": str(e)}

    protein_id = (meta.get("protein_id") or "").strip()
    if not protein_id:
        protein_id = protein_dir.name.strip()

    xml_text = await fetch_xml(session, protein_id)
    xml_urls, xml_colors = parse_xml_for_urls(xml_text)
    xml_total = len(xml_urls)

    meta_urls, meta_colors, files_found, files_expected = gather_meta_urls_and_files(meta, protein_dir)
    meta_total = len(meta_urls)

    inter = xml_urls & meta_urls
    only_xml = xml_urls - meta_urls
    only_meta = meta_urls - xml_urls

    ok = (not only_xml) and (not only_meta) and (files_found == files_expected)

    protein_id_clean = protein_id.strip()
    status_text = "[green bold]✓ Match[/bold green]" if ok else "[red bold]✗ Mismatch[/red bold]"

    logging.info(
        f"{protein_id_clean} {status_text} | XML:{xml_total} | META:{meta_total} | Intersection:{len(inter)} | "
        f"Files:{files_found}/{files_expected}"
    )

    if not ok:
        if only_xml:
            logging.warning(f"  [yellow]In XML but missing in metadata: {len(only_xml)}[/yellow]")
            for u in sorted(only_xml):
                logging.debug(f"    [yellow]- {u.strip()}[/yellow]")
        if only_meta:
            logging.warning(f"  [cyan]In metadata but missing in XML: {len(only_meta)}[/cyan]")
            for u in sorted(only_meta):
                logging.debug(f"    [cyan]- {u.strip()}[/cyan]")

    return {
        "protein_id": protein_id,
        "ok": ok,
        "xml_total": xml_total,
        "meta_total": meta_total,
        "intersection": len(inter),
        "only_xml": len(only_xml),
        "only_meta": len(only_meta),
        "files_found": files_found,
        "files_expected": files_expected,
        "xml_channels": dict(xml_colors),
        "meta_channels": dict(meta_colors),
    }

async def main():
    """
    Main entry point to verify HPA download results against metadata and local files.

    Parses command-line arguments, sets up logging, runs concurrent verification tasks,
    and outputs a summary table and optional JSON summary.
    """
    parser = argparse.ArgumentParser(description="Verify HPA download results (XML vs metadata vs local files)")
    parser.add_argument("-i", "--indir", default="./HPA_download", help="metadata root directory (default ./HPA_download)")
    parser.add_argument("-o", "--out", default="./verify_stats.json", help="output summary JSON path")
    parser.add_argument("-c", "--concurrency", type=int, default=8, help="concurrent requests (default 8)")
    parser.add_argument("-D", "--debug", action="store_true", help="print detailed difference lists")
    args = parser.parse_args()

    setup_logging(debug=args.debug)

    indir = Path(args.indir).resolve()
    meta_files: List[Path] = list(indir.glob("*/metadata.json"))
    if not meta_files:
        logging.warning(f"[yellow]No metadata.json found under {indir}[/yellow]")
        return

    logging.info(f"Verifying {len(meta_files)} proteins (root dir: ./{indir.name})")

    connector = aiohttp.TCPConnector(limit_per_host=args.concurrency)
    timeout = aiohttp.ClientTimeout(total=90)
    async with aiohttp.ClientSession(
        connector=connector,
        timeout=timeout,
        headers={"User-Agent": "Mozilla/5.0"}
    ) as session:

        results: List[Dict] = []
        sem = asyncio.Semaphore(args.concurrency)

        async def run_one(path: Path):
            async with sem:
                return await verify_protein(session, path)

        tasks = [run_one(p) for p in meta_files]

        with Progress(
            SpinnerColumn(),
            TextColumn("[bold blue]Verifying"),
            BarColumn(),
            TaskProgressColumn(),
            TimeElapsedColumn(),
        ) as progress:
            task = progress.add_task("verify", total=len(tasks))
            for fut in asyncio.as_completed(tasks):
                res = await fut
                results.append(res)
                progress.update(task, advance=1)

    total = len(results)
    ok_count = sum(1 for r in results if r.get("ok"))
    fail_count = total - ok_count
    sum_xml = sum(r.get("xml_total", 0) for r in results)
    sum_meta = sum(r.get("meta_total", 0) for r in results)
    sum_inter = sum(r.get("intersection", 0) for r in results)
    sum_only_xml = sum(r.get("only_xml", 0) for r in results)
    sum_only_meta = sum(r.get("only_meta", 0) for r in results)
    sum_files_found = sum(r.get("files_found", 0) for r in results)
    sum_files_expected = sum(r.get("files_expected", 0) for r in results)

    total_xml_channels = Counter()
    total_meta_channels = Counter()
    for r in results:
        total_xml_channels.update(r.get("xml_channels", {}))
        total_meta_channels.update(r.get("meta_channels", {}))
    total_xml_channels_list = sorted(total_xml_channels.keys())
    total_meta_channels_list = sorted(total_meta_channels.keys())
    color_xml_str = ", ".join(total_xml_channels_list) or "None"
    color_meta_str = ", ".join(total_meta_channels_list) or "None"

    table = Table(title="Verification Summary", show_lines=False)
    table.add_column("Item", justify="left")
    table.add_column("Count", justify="right")

    table.add_row("Total proteins", str(total))
    table.add_row("Pass / Fail", f"{ok_count} / {fail_count}")
    table.add_row("XML single channels total", str(sum_xml))
    table.add_row("META single channels total", str(sum_meta))
    table.add_row("Intersection total", str(sum_inter))
    table.add_row("XML only total", str(sum_only_xml))
    table.add_row("META only total", str(sum_only_meta))
    table.add_row("Local files found / expected", f"{sum_files_found} / {sum_files_expected}")
    table.add_row("Channels (XML)", color_xml_str)
    table.add_row("Channels (META)", color_meta_str)

    summary = {
        "total_proteins": total,
        "pass": ok_count,
        "fail": fail_count,
        "xml_total": sum_xml,
        "meta_total": sum_meta,
        "intersection_total": sum_inter,
        "only_xml_total": sum_only_xml,
        "only_meta_total": sum_only_meta,
        "files_found_total": sum_files_found,
        "files_expected_total": sum_files_expected,
        "per_protein": results,
    }
    out_path = Path(args.out).resolve()
    try:
        out_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
        logging.info(f"Summary JSON written to ./{out_path.name}")
    except Exception as e:
        logging.error(f"Failed to write summary JSON: {e}")
    
    console.print(table)

if __name__ == "__main__":
    asyncio.run(main())
