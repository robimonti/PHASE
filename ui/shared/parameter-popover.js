/* One popover for all parameters: shown on hover or keyboard focus, kept
   open by a click until the next click outside or Escape. */
const PhaseParamHelp = (() => {
  let popover = null;
  let owner = null;
  let pinned = false;

  function ensurePopover() {
    if (popover) return popover;
    popover = document.createElement("div");
    popover.className = "param-help-popover";
    popover.setAttribute("role", "tooltip");
    popover.id = "param-help-popover";
    popover.hidden = true;
    document.body.appendChild(popover);
    document.addEventListener("click", event => {
      if (!pinned || event.target.closest(".param-info") || event.target.closest(".param-help-popover")) return;
      hide(true);
    });
    document.addEventListener("keydown", event => { if (event.key === "Escape") hide(true); });
    window.addEventListener("resize", () => hide(true));
    document.addEventListener("scroll", () => { if (owner) place(owner); }, true);
    return popover;
  }

  function fill(id, label, help) {
    const box = ensurePopover();
    box.replaceChildren();
    const head = document.createElement("div");
    head.className = "param-help-head";
    const title = document.createElement("strong"); title.textContent = label;
    const code = document.createElement("code"); code.textContent = id;
    head.append(title, code);
    const what = document.createElement("p"); what.textContent = help.what;
    box.append(head, what);
    if (help.effects?.length) {
      const effects = document.createElement("dl");
      effects.className = "param-help-effects";
      help.effects.forEach(([choice, effect]) => {
        const term = document.createElement("dt"); term.textContent = choice;
        const detail = document.createElement("dd"); detail.textContent = effect;
        effects.append(term, detail);
      });
      box.appendChild(effects);
    }
    if (help.uses?.length) {
      const heading = document.createElement("div");
      heading.className = "param-help-label";
      heading.textContent = "Typical use";
      const list = document.createElement("ul");
      help.uses.forEach(use => { const item = document.createElement("li"); item.textContent = use; list.appendChild(item); });
      box.append(heading, list);
    }
    if (help.defaults) {
      const defaults = document.createElement("p");
      defaults.className = "param-help-defaults";
      defaults.textContent = `Default: ${help.defaults}`;
      box.appendChild(defaults);
    }
  }

  function place(button) {
    const box = ensurePopover();
    const anchor = button.getBoundingClientRect();
    const width = Math.min(360, window.innerWidth - 24);
    box.style.width = `${width}px`;
    let left = Math.min(Math.max(12, anchor.left - 16), window.innerWidth - width - 12);
    let top = anchor.bottom + 8;
    const height = box.offsetHeight;
    if (top + height > window.innerHeight - 12) top = Math.max(12, anchor.top - height - 8);
    box.style.left = `${left}px`;
    box.style.top = `${top}px`;
  }

  function show(button, keep) {
    fill(button.dataset.helpId, button.dataset.helpLabel, button.helpContent);
    const box = ensurePopover();
    box.hidden = false;
    owner?.setAttribute("aria-expanded", "false");
    owner = button;
    pinned = Boolean(keep);
    button.setAttribute("aria-expanded", "true");
    place(button);
  }

  function hide(force) {
    if (!popover || (pinned && !force)) return;
    popover.hidden = true;
    owner?.setAttribute("aria-expanded", "false");
    owner = null;
    pinned = false;
  }

  /** "i" button for parameter ID, or null when there is no guidance. */
  function button(id, label, help) {
    if (!help) return null;
    const element = document.createElement("button");
    element.type = "button";
    element.helpContent = help;
    element.className = "param-info";
    element.textContent = "i";
    element.dataset.helpId = id;
    element.dataset.helpLabel = label;
    element.setAttribute("aria-label", `About ${label}`);
    element.setAttribute("aria-describedby", "param-help-popover");
    element.setAttribute("aria-expanded", "false");
    element.addEventListener("mouseenter", () => { if (!pinned) show(element, false); });
    element.addEventListener("mouseleave", () => hide(false));
    element.addEventListener("focus", () => { if (!pinned) show(element, false); });
    element.addEventListener("blur", () => hide(false));
    element.addEventListener("click", event => {
      event.preventDefault();
      if (pinned && owner === element) hide(true);
      else show(element, true);
    });
    return element;
  }

  return { button, hide };
})();
