"""Exercise the unmodified layout workflow, including upload and download."""
import json
import re
import sys
from pathlib import Path
from playwright.sync_api import sync_playwright, expect

fixture = Path(__file__).parent / "fixtures" / "exact.json"
base = sys.argv[1] if len(sys.argv) > 1 else "http://127.0.0.1:10000"
with sync_playwright() as client:
    browser = client.chromium.launch()
    page = browser.new_page(accept_downloads=True)
    page.goto(base)
    expect(page.get_by_text("API Online")).to_be_visible(timeout=15_000)
    expect(page.get_by_text("Đã nạp mẫu:", exact=False)).to_be_visible()
    page.locator('input[type="file"]').set_input_files(fixture)
    expect(page.get_by_text("Đã nhập đề: exact.json")).to_be_visible()
    page.get_by_role("button", name=re.compile("^competition$", re.I)).click()
    page.get_by_role("button", name="Tối ưu", exact=True).click()
    expect(page.get_by_text("Hoàn tất: 1/1 bộ", exact=False)).to_be_visible(timeout=30_000)
    expect(page.locator("canvas").first).to_be_visible()
    with page.expect_download() as download:
        page.get_by_role("button", name="Xuất JSON").click()
    result = download.value
    assert result.suggested_filename == "nestra_exact_placements.json"
    output = json.loads(result.path().read_bytes())
    assert len(output["placements"]) == 2
    verdict = page.request.post(f"{base}/api/validate", data={
        "input_data": json.loads(fixture.read_bytes()), "output_data": output,
    }).json()
    assert verdict["valid"] and verdict["num_sets"] == 1
    print("JSON import, rendered layout and exact JSON export passed")
