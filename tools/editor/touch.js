// The structural editor uses mouse events on its SVG and on document.
// Keep the translation local to that drawing surface, not menus or inputs.
export function enableTouch(root) {
  const canvas = 'svg[data-testid="canvas"]';
  const bar = document.getElementById("touch-tools");
  const visible = selector => Array.from(root.querySelectorAll(selector))
    .find(node => node.getClientRects().length);
  const tool = id => visible(`[data-testid="${id}"]`);
  let active;
  const selected = button => button?.className.toLowerCase().includes("selected");
  const bondTool = () => selected(tool("bonds"));

  function syncTools() {
    const bond = tool("bonds");
    for (const button of bar.children) {
      const id = button.dataset.tool;
      if (id.startsWith("zoom-")) {
        button.disabled = !tool("zoom-selector");
        continue;
      }
      const native = id.startsWith("bond-") ? bond : tool(id);
      button.disabled = !native || native.disabled;
      if (["undo", "redo", "clear-canvas"].includes(id)) continue;
      const matches = native !== bond || bond?.title.startsWith(button.textContent + " Bond");
      button.setAttribute("aria-pressed", String(Boolean(matches && selected(native))));
    }
  }

  function mouse(type, event, buttons) {
    const {clientX, clientY, screenX, screenY} = event;
    const target = document.elementFromPoint(clientX, clientY);
    const node = active.svg.contains(target) ? target : active.svg;
    node.dispatchEvent(new MouseEvent(type, {
      bubbles: type !== "mouseleave", cancelable: true, view: window,
      clientX, clientY, screenX, screenY, button: 0, buttons
    }));
  }

  function down(e) {
    const svg = e.target.closest(canvas);
    if (!svg || e.pointerType === "mouse" || e.button !== 0) return;
    e.preventDefault(); // Suppress the browser's delayed compatibility mouse events.
    if (!e.isPrimary || active) return;
    bar.hidden = false;
    svg.setPointerCapture(e.pointerId);
    active = {id: e.pointerId, svg, start: e, moved: false, bond: bondTool()};
    if (!active.bond) press(e);
  }

  function press(e) {
    mouse("mouseover", e, 0);
    mouse("mousemove", e, 0);
    mouse("mousedown", e, 1);
  }

  function move(e) {
    if (active?.id !== e.pointerId) return;
    const {start} = active;
    // Do not turn the small wobble of a fingertip into a second atom.
    if (!active.moved && Math.hypot(e.clientX-start.clientX, e.clientY-start.clientY) < 6) return;
    active.moved = true;
    if (!active.bond) return mouse("mousemove", e, 1);
    // A Ketcher bond commits even on a zero-length mouseup. Defer it until
    // release so an interrupted swipe cannot add a stray fragment.
    if (!active.guide) {
      active.guide = document.createElement("div");
      active.guide.style.cssText = `position:fixed;pointer-events:none;z-index:9999;
        height:3px;background:#11675d;transform-origin:left center;
        left:${start.clientX}px;top:${start.clientY}px`;
      document.body.append(active.guide);
    }
    const dx = e.clientX - start.clientX, dy = e.clientY - start.clientY;
    active.guide.style.width = `${Math.hypot(dx, dy)}px`;
    active.guide.style.transform = `rotate(${Math.atan2(dy, dx)}rad)`;
  }

  function finish(e) {
    if (active?.id !== e.pointerId) return;
    const cancel = e.type !== "pointerup";
    if (!cancel) move(e);
    active.guide?.remove();
    if (active.bond) {
      if (cancel || !active.svg.isConnected) {
        active = undefined;
        return;
      }
      press(active.start);
      if (active.moved) mouse("mousemove", e, 1);
    }
    const point = cancel || !active.moved ? active.start : e;
    mouse("mouseup", point, 0);
    active.svg.parentElement?.dispatchEvent(new MouseEvent("mouseleave", {view: window}));
    active = undefined;
  }

  root.addEventListener("pointerdown", down, true);
  root.addEventListener("pointermove", move, true);
  for (const event of ["pointerup", "pointercancel", "lostpointercapture"]) {
    root.addEventListener(event, finish, true);
  }
  root.addEventListener("contextmenu", e => {
    if (e.target.closest(canvas) && (active || e.pointerType === "touch")) e.preventDefault();
  }, true);

  // Invoke the existing tools so that history and the active toolbar icon
  // remain in sync, including when switching between finger and mouse.
  function choose(id) {
    if (id.startsWith("zoom-")) {
      tool("zoom-selector")?.click();
      requestAnimationFrame(() => {
        const item = tool(id);
        item?.click();
        // This menu stays open for repeated native zoom commands.
        item?.closest(".MuiModal-root")?.querySelector(".MuiBackdrop-root")?.click();
      });
      return;
    }
    if (!id.startsWith("bond-")) return tool(id)?.click();
    if (!tool(id)) {
      tool("bonds-drop-down-button")?.querySelector('[data-testid="dropdown-expand"]')
        ?.dispatchEvent(new MouseEvent("click", {bubbles: true}));
    }
    requestAnimationFrame(() => tool(id)?.click());
  }
  bar.hidden = !matchMedia("(any-pointer: coarse)").matches && !navigator.maxTouchPoints;
  // Track changes from the native palette as well as the shortcuts.
  let pending = false;
  new MutationObserver(() => {
    if (bar.hidden || pending) return;
    pending = true;
    requestAnimationFrame(() => {
      pending = false;
      syncTools();
    });
  }).observe(root, {subtree: true, childList: true, attributes: true,
                    attributeFilter: ["class", "title", "disabled"]});
  bar.addEventListener("click", e => {
    const id = e.target.dataset.tool;
    if (!id || active) return;
    choose(id);
    if (id === "clear-canvas") requestAnimationFrame(() => choose("bond-single"));
  });
}
