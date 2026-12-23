"use strict";
/*
 * PHASE run monitor: the status card, stage list and filtered log shared by
 * the Preprocessing, StaMPS and Model run pages.
 *
 * Each module keeps its own progress logic and only hands the monitor what
 * to show: PhaseRunMonitor.attach(root) once, then setStatus(), setStages(),
 * setEntries() and append(). Nothing here talks to MATLAB.
 */
const PhaseRunMonitor = (() => {
  const RING_LENGTH = 2 * Math.PI * 26;   // circle radius 26 in a 64 viewBox
  const FOLLOW_SLACK = 24;                // px from the bottom that still counts as "at the end"
  const VISIBLE_LINES = 1500;             // longer logs show their end; "Show all" lifts the limit

  // Message levels. Counts such as "0 errors" or a mention of the error log
  // are not errors; the old rule coloured them red.
  const NOT_AN_ERROR = /\b(?:0|no|zero|without)\s+(?:errors?|failures?|warnings?)\b|\berrors?\s*[:=]\s*0\b|\berror\s+log\b|[:=]\s*0\s*$/i;
  const ERROR = /\b(?:error|errors|failed|failure|fatal|exception|segmentation|cannot|could not|unable to|not found|aborted|traceback|out of memory)\b/i;
  const WARNING = /\b(?:warning|warn|deprecated|missing|skipp(?:ed|ing)|retry(?:ing)?|timed out|timeout)\b/i;
  const SUCCESS = /\b(?:finished|completed|successfully|succeeded|done)\b/i;
  // Decorated section headings ("### Step 7 · Estimate DEM error ###") come
  // first: a step name may contain "error". "STEP 2: … failed" is still an error.
  const RULE = /^\s*(?:-{3,}|={3,}|#{2,})/;
  const HEADING = /\bSTEP\s+\d+\s*:|^\s*Step\s+\d+\b/i;

  /** Level of a log message: error, warning, success, step or "". */
  function classify(message) {
    const text = String(message || "");
    if (RULE.test(text)) return "step";
    const harmless = NOT_AN_ERROR.test(text);
    if (!harmless && ERROR.test(text)) return "error";
    if (!harmless && WARNING.test(text)) return "warning";
    if (HEADING.test(text)) return "step";
    if (SUCCESS.test(text)) return "success";
    return "";
  }

  /** Seconds as "1h 02m", "12m 03s" or "45s". */
  function duration(rawSeconds) {
    const total = Math.max(0, Math.round(Number(rawSeconds) || 0));
    const hours = Math.floor(total / 3600);
    const minutes = Math.floor((total % 3600) / 60);
    const seconds = total % 60;
    if (hours) return `${hours}h ${String(minutes).padStart(2, "0")}m`;
    if (minutes) return `${minutes}m ${String(seconds).padStart(2, "0")}s`;
    return `${seconds}s`;
  }

  /** Remaining time as an honest range: "12–20 min", "2 h 10 min – 3 h". */
  function remaining(low, high) {
    const step = high < 600 ? 1 : high < 3600 ? 5 : high < 21600 ? 10 : 30;
    const from = Math.floor(low / 60 / step) * step;
    const to = Math.max(1, Math.ceil(high / 60 / step) * step);
    const text = minutes => {
      const hours = Math.floor(minutes / 60);
      const rest = minutes % 60;
      return hours ? `${hours} h${rest ? ` ${rest} min` : ""}` : `${minutes} min`;
    };
    if (from <= 0) return to <= 1 ? "Less than 1 min" : `Up to ${text(to)}`;
    if (from === to) return `About ${text(to)}`;
    return to < 60 ? `${from}–${to} min` : `${text(from)} – ${text(to)}`;
  }

  const STATE_TEXT = {
    running: { badge: "Running", title: "Processing" },
    success: { badge: "Completed", title: "Processing completed" },
    error: { badge: "Failed", title: "Processing stopped with an error" },
    failed: { badge: "Failed", title: "Processing stopped with an error" },
    stopped: { badge: "Stopped", title: "Processing stopped" },
    idle: { badge: "Ready", title: "Ready to start" },
  };

  function attach(root) {
    if (!root) return null;
    const q = selector => root.querySelector(selector);
    const nodes = {
      hero: q("[data-run-hero]"),
      badge: q("[data-run-badge]"),
      title: q("[data-run-title]"),
      phase: q("[data-run-phase]"),
      ring: q("[data-run-ring]"),
      ringValue: q("[data-run-ring] .ring-value"),
      percent: q("[data-run-percent]"),
      elapsed: q("[data-run-elapsed]"),
      eta: q("[data-run-eta]"),
      etaBlock: q("[data-run-eta-block]"),
      started: q("[data-run-started]"),
      startedBlock: q("[data-run-started-block]"),
      callout: q("[data-run-callout]"),
      stages: q("[data-run-stages]"),
      stagesCard: q("[data-run-stages-card]"),
      console: q("[data-run-console]"),
      count: q("[data-run-count]"),
      filters: Array.from(root.querySelectorAll("[data-run-filter]")),
      jump: q("[data-run-jump]"),
    };
    const monitor = {
      entries: [],
      counts: { all: 0, warning: 0, error: 0 },
      filter: "all",
      showAll: false,
      follow: true,
      status: "idle",
      firstError: null,
      setStatus,
      setStages,
      setEntries,
      append,
      clear,
    };
    if (nodes.ringValue) nodes.ringValue.style.strokeDasharray = `${RING_LENGTH} ${RING_LENGTH}`;

    nodes.filters.forEach(button => button.addEventListener("click", () => {
      monitor.filter = button.dataset.runFilter;
      monitor.follow = true;
      renderConsole();
    }));
    nodes.console?.addEventListener("scroll", () => {
      const node = nodes.console;
      monitor.follow = node.scrollHeight - node.scrollTop - node.clientHeight <= FOLLOW_SLACK;
      nodes.jump?.classList.toggle("hidden", monitor.follow);
    });
    nodes.jump?.addEventListener("click", () => {
      monitor.follow = true;
      scrollToEnd();
    });

    /** Status card: STATUS is the module state (idle, running, success, error, stopped). */
    function setStatus(info = {}) {
      const status = STATE_TEXT[info.status] ? info.status : "idle";
      monitor.status = status;
      const text = STATE_TEXT[status];
      const percentage = Math.max(0, Math.min(100, Number(info.percentage) || 0));
      nodes.hero?.setAttribute("data-state", status);
      if (nodes.badge) nodes.badge.textContent = text.badge;
      if (nodes.title) nodes.title.textContent = info.title || text.title;
      if (nodes.phase) nodes.phase.textContent = info.phase || (status === "idle" ? "Start processing to follow it here." : "");
      if (nodes.percent) nodes.percent.textContent = `${Math.round(percentage)}%`;
      if (nodes.ringValue) nodes.ringValue.style.strokeDashoffset = String(RING_LENGTH * (1 - percentage / 100));
      nodes.ring?.classList.toggle("indeterminate", Boolean(info.indeterminate) && status === "running");
      const elapsed = Number(info.elapsedSeconds);
      if (nodes.elapsed) nodes.elapsed.textContent = Number.isFinite(elapsed) && (elapsed > 0 || status !== "idle") ? duration(elapsed) : "—";
      const eta = Number(info.etaSeconds);
      const showEta = status === "running" && info.etaSeconds !== undefined;
      nodes.etaBlock?.classList.toggle("hidden", !showEta);
      const etaHigh = Number(info.etaHighSeconds);
      if (nodes.eta) {
        nodes.eta.textContent = !(Number.isFinite(eta) && eta >= 0) ? "Estimating…"
          : Number.isFinite(etaHigh) && etaHigh >= eta ? remaining(eta, etaHigh) : duration(eta);
      }
      nodes.startedBlock?.classList.toggle("hidden", !info.startedAt);
      if (nodes.started && info.startedAt) nodes.started.textContent = clockTime(info.startedAt);
      renderCallout(info);
    }

    /** Stage list: [{label, detail, state}] with state done, active, pending, failed or skipped. */
    function setStages(stages) {
      if (!nodes.stages) return;
      const list = Array.isArray(stages) ? stages : [];
      nodes.stagesCard?.classList.toggle("hidden", list.length === 0);
      const fragment = document.createDocumentFragment();
      list.forEach(stage => {
        const item = document.createElement("li");
        item.className = `run-stage ${stage.state || "pending"}`;
        if (stage.state === "active") item.setAttribute("aria-current", "step");
        const label = document.createElement("span");
        label.className = "run-stage-label";
        label.textContent = stage.label;
        const detail = document.createElement("span");
        detail.className = "run-stage-detail";
        detail.textContent = stage.detail || STAGE_NOTE[stage.state] || "";
        const mark = document.createElement("span");
        mark.className = "run-stage-mark";
        mark.setAttribute("aria-hidden", "true");
        const text = document.createElement("span");
        text.className = "run-stage-text";
        text.append(label, detail);
        item.append(mark, text);
        fragment.appendChild(item);
      });
      nodes.stages.replaceChildren(fragment);
    }

    /** Replace the whole log (live diary re-read, state update). */
    function setEntries(entries) {
      monitor.entries = (Array.isArray(entries) ? entries : []).map(normalise);
      recount();
      renderConsole();
    }

    /** Add one message to the log. */
    function append(entry) {
      const item = normalise(entry);
      monitor.entries.push(item);
      count(item);
      if (matches(item)) {
        if (!monitor.showAll && nodes.console && nodes.console.childElementCount > VISIBLE_LINES + 100) {
          renderConsole();
          return;
        }
        nodes.console?.querySelector(".console-empty")?.remove();
        nodes.console?.appendChild(lineElement(item));
        if (monitor.follow) scrollToEnd();
      }
      renderCounts();
    }

    /** Empty the view (the MATLAB log is not touched). */
    function clear() { setEntries([]); }

    function normalise(entry) {
      const message = typeof entry === "string" ? entry : String(entry?.message ?? "");
      const time = typeof entry === "string" ? "" : String(entry?.time ?? "");
      return { time, message, level: classify(message) };
    }

    function recount() {
      monitor.counts = { all: 0, warning: 0, error: 0 };
      monitor.firstError = null;
      monitor.entries.forEach(count);
    }

    function count(item) {
      monitor.counts.all += 1;
      if (item.level === "error") {
        monitor.counts.error += 1;
        if (!monitor.firstError) monitor.firstError = { item, index: monitor.counts.all - 1 };
      }
      if (item.level === "warning") monitor.counts.warning += 1;
    }

    function matches(item) {
      if (monitor.filter === "error") return item.level === "error";
      if (monitor.filter === "warning") return item.level === "warning";
      return true;
    }

    function renderConsole() {
      if (!nodes.console) return;
      const matching = monitor.entries.filter(matches);
      const hidden = monitor.showAll ? 0 : Math.max(0, matching.length - VISIBLE_LINES);
      const visible = hidden ? matching.slice(hidden) : matching;
      const fragment = document.createDocumentFragment();
      if (hidden) {
        const more = document.createElement("div");
        more.className = "console-more";
        more.append(`Showing the last ${visible.length.toLocaleString("en-US")} of ${matching.length.toLocaleString("en-US")} lines.`);
        const button = document.createElement("button");
        button.type = "button";
        button.textContent = "Show all";
        button.addEventListener("click", () => { monitor.showAll = true; monitor.follow = false; renderConsole(); });
        more.appendChild(button);
        fragment.appendChild(more);
      }
      visible.forEach(item => fragment.appendChild(lineElement(item)));
      if (!visible.length) {
        const empty = document.createElement("div");
        empty.className = "console-empty";
        empty.textContent = monitor.entries.length
          ? (monitor.filter === "error" ? "No errors in this log." : "No warnings in this log.")
          : "Messages appear here when processing starts.";
        fragment.appendChild(empty);
      }
      nodes.console.classList.toggle("no-time", !monitor.entries.some(item => item.time));
      nodes.console.replaceChildren(fragment);
      if (monitor.follow) scrollToEnd();
      renderCounts();
      renderCallout();
    }

    function renderCounts() {
      const { all, warning, error } = monitor.counts;
      if (nodes.count) nodes.count.textContent = `${all.toLocaleString("en-US")} ${all === 1 ? "line" : "lines"}`;
      nodes.filters.forEach(button => {
        const kind = button.dataset.runFilter;
        const active = kind === monitor.filter;
        button.classList.toggle("active", active);
        button.setAttribute("aria-pressed", String(active));
        const badge = button.querySelector("[data-run-filter-count]");
        if (badge) {
          const value = kind === "error" ? error : kind === "warning" ? warning : all;
          badge.textContent = value ? value.toLocaleString("en-US") : "";
        }
      });
    }

    let lastInfo = {};
    function renderCallout(info) {
      if (info) lastInfo = info;
      const node = nodes.callout;
      if (!node) return;
      const status = monitor.status;
      let tone = "";
      let title = "";
      let body = "";
      const firstError = monitor.firstError;
      if ((status === "error" || status === "failed") && firstError) {
        tone = "danger";
        title = "First error";
        body = errorText(firstError);
      } else if (status === "error" || status === "failed") {
        tone = "danger";
        title = "Processing failed";
        body = lastInfo.phase || "See the processing log for details.";
      } else if (status === "success") {
        tone = "success";
        title = `Completed${Number(lastInfo.elapsedSeconds) > 0 ? ` in ${duration(lastInfo.elapsedSeconds)}` : ""}`;
        const { warning, error } = monitor.counts;
        body = warning || error
          ? `${plural(warning, "warning")}${error ? ` and ${plural(error, "error message")}` : ""} in the log. Review them before using the results.`
          : "No warnings in the log.";
      } else if (status === "stopped") {
        tone = "neutral";
        title = "Stopped";
        body = lastInfo.phase || "Processing was stopped before the end.";
      }
      node.className = `run-callout ${tone}${tone ? "" : " hidden"}`;
      node.replaceChildren();
      if (!tone) return;
      const heading = document.createElement("strong");
      heading.textContent = title;
      const text = document.createElement("span");
      text.textContent = body;
      if (tone === "danger" && firstError?.item.time) {
        const time = document.createElement("time");
        time.textContent = firstError.item.time;
        heading.append(" ", time);
      }
      node.append(heading, text);
      if ((tone === "danger" && monitor.counts.error) || (tone === "success" && (monitor.counts.warning || monitor.counts.error))) {
        const button = document.createElement("button");
        button.type = "button";
        button.className = "button ghost";
        button.textContent = tone === "danger" ? "Show errors" : "Show warnings";
        button.addEventListener("click", () => {
          monitor.filter = tone === "danger" ? "error" : "warning";
          monitor.follow = true;
          renderConsole();
          nodes.console?.scrollIntoView({ block: "nearest" });
        });
        node.appendChild(button);
      }
    }

    /** The first error line, with the next line when it carries the message
     *  (MATLAB prints "Error using f (line N)" and then the reason). */
    function errorText(found) {
      const next = monitor.entries[found.index + 1];
      const matlabHeader = /^\s*Error (?:using|in)\b/i.test(found.item.message);
      const detail = matlabHeader && next && next.level !== "step" ? ` — ${next.message.trim()}` : "";
      return `${found.item.message.trim()}${detail}`;
    }

    function scrollToEnd() {
      const node = nodes.console;
      if (!node) return;
      node.scrollTop = node.scrollHeight;
      nodes.jump?.classList.add("hidden");
    }

    return monitor;
  }

  const STAGE_NOTE = { done: "Done", skipped: "Not in this run", failed: "Stopped here" };

  function lineElement(item) {
    const line = document.createElement("div");
    line.className = `log-line${item.level ? ` ${item.level}` : ""}`;
    const time = document.createElement("span");
    time.className = "log-time";
    time.textContent = item.time;
    const message = document.createElement("span");
    message.className = `log-message${item.level ? ` ${item.level}` : ""}`;
    message.textContent = item.message;
    line.append(time, message);
    return line;
  }

  function clockTime(value) {
    const date = value instanceof Date ? value : new Date(value);
    if (Number.isNaN(date.getTime())) return String(value);
    return date.toLocaleTimeString("en-GB", { hour: "2-digit", minute: "2-digit" });
  }

  function plural(value, word) { return `${value} ${word}${value === 1 ? "" : "s"}`; }

  return { attach, classify, duration, remaining };
})();
