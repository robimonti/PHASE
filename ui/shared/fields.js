/* Locale-independent number and date fields (every module).
 *
 * Chromium draws <input type="number"> and <input type="date"> in the
 * operating-system locale, whatever the page language: on an Italian system a
 * number shows "1,5" and a date "gg/mm/aaaa". PHASE values are always written
 * with a decimal point and as YYYY-MM-DD, so this script turns those inputs
 * into text fields as soon as they enter the page:
 *   - numbers keep their value; a typed comma becomes a point;
 *   - dates show YYYY-MM-DD (YYYYMMDD is accepted) and keep a calendar
 *     button that opens the system date picker.
 * The value read by the modules is unchanged: "1.5" and "2024-03-05".
 */
(function () {
  "use strict";

  const DATE_PATTERN = /^(\d{4})-?(\d{2})-?(\d{2})$/;
  const CALENDAR_ICON = '<svg viewBox="0 0 16 16" width="14" height="14" aria-hidden="true">' +
    '<rect x="2" y="3" width="12" height="11" rx="2" fill="none" stroke="currentColor" stroke-width="1.4"/>' +
    '<path d="M2 6.5h12M5.5 1.5v3M10.5 1.5v3" stroke="currentColor" stroke-width="1.4" stroke-linecap="round"/></svg>';

  /** YYYY-MM-DD for a valid calendar date written as YYYY-MM-DD or YYYYMMDD, else null. */
  function isoDate(text) {
    const match = DATE_PATTERN.exec(String(text || "").trim());
    if (!match) return null;
    const [, y, m, d] = match;
    const date = new Date(Date.UTC(Number(y), Number(m) - 1, Number(d)));
    if (date.getUTCFullYear() !== Number(y) || date.getUTCMonth() !== Number(m) - 1 ||
        date.getUTCDate() !== Number(d)) return null;
    return `${y}-${m}-${d}`;
  }

  /** Replace commas with points while typing, keeping the caret in place. */
  function decimalPoint(input) {
    if (input.dataset.decimalPoint) return;
    input.dataset.decimalPoint = "true";
    input.addEventListener("input", () => {
      if (!input.value.includes(",")) return;
      const caret = input.selectionStart;
      input.value = input.value.replace(/,/g, ".");
      if (caret !== null) input.setSelectionRange(caret, caret);
    });
  }

  function upgradeNumber(input) {
    input.type = "text";
    input.dataset.numeric = "true";
    input.inputMode = "decimal";
    input.autocomplete = "off";
    input.spellcheck = false;
    decimalPoint(input);
  }

  function upgradeDate(input) {
    const value = input.value;
    input.type = "text";
    input.value = value;
    input.dataset.date = "true";
    if (!input.placeholder) input.placeholder = "YYYY-MM-DD";
    input.maxLength = 10;
    input.inputMode = "numeric";
    input.autocomplete = "off";
    input.spellcheck = false;

    const wrap = document.createElement("span");
    wrap.className = "date-field";
    input.parentNode.insertBefore(wrap, input);
    wrap.appendChild(input);

    const button = document.createElement("button");
    button.type = "button";
    button.className = "date-picker-button";
    button.title = "Choose date";
    button.setAttribute("aria-label", "Choose date");
    button.innerHTML = CALENDAR_ICON;
    const picker = document.createElement("input");
    picker.type = "date";
    picker.className = "date-picker-proxy";
    picker.tabIndex = -1;
    picker.setAttribute("aria-hidden", "true");
    picker.dataset.dateProxy = "true";
    wrap.append(button, picker);

    // Normalise before the module's own change handlers run.
    input.addEventListener("change", () => {
      const normalised = isoDate(input.value);
      if (normalised) input.value = normalised;
      const invalid = input.value.trim() !== "" && !normalised;
      input.setAttribute("aria-invalid", invalid ? "true" : "false");
    }, { capture: true });
    button.addEventListener("click", () => {
      if (input.disabled || input.readOnly) return;
      picker.value = isoDate(input.value) || "";
      try { picker.showPicker(); } catch { picker.focus(); picker.click(); }
    });
    picker.addEventListener("change", () => {
      if (!picker.value) return;
      input.value = picker.value;
      input.setAttribute("aria-invalid", "false");
      input.dispatchEvent(new Event("input", { bubbles: true }));
      input.dispatchEvent(new Event("change", { bubbles: true }));
    });
  }

  function upgrade(root) {
    if (!(root instanceof Element)) return;
    const inputs = root.matches("input") ? [root] : root.querySelectorAll("input");
    inputs.forEach(input => {
      if (input.dataset.dateProxy) return;
      if (input.type === "number") upgradeNumber(input);
      else if (input.type === "date") upgradeDate(input);
      else if (input.inputMode === "decimal") decimalPoint(input);
    });
  }

  new MutationObserver(records => records.forEach(record =>
    record.addedNodes.forEach(upgrade))).observe(document.documentElement, { childList: true, subtree: true });
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", () => upgrade(document.body));
  } else {
    upgrade(document.body);
  }
  window.PhaseFields = { isoDate, upgrade };
})();
