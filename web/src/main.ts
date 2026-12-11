import "./style.css";
import { createApp } from "./ui/app";

const root = document.getElementById("app");
if (root) {
  const tabs = document.createElement("nav");
  tabs.className = "tabs";
  const b2 = Object.assign(document.createElement("button"), { textContent: "2B laboratuvar" });
  const b3 = Object.assign(document.createElement("button"), { textContent: "3B hacim akışı" });
  b2.dataset.testid = "tab-2d";
  b3.dataset.testid = "tab-3d";
  const pane2 = document.createElement("div");
  const pane3 = document.createElement("div");
  pane3.className = "lab";
  pane3.hidden = true;
  tabs.append(b2, b3);
  root.append(tabs, pane2, pane3);
  createApp(pane2);
  let view3d: Promise<unknown> | null = null;
  const show = (three: boolean): void => {
    pane2.hidden = three;
    pane3.hidden = !three;
    b2.classList.toggle("on", !three);
    b3.classList.toggle("on", three);
    if (three && !view3d) view3d = import("./ui/view3d").then((m) => m.createView3D(pane3));
  };
  b2.addEventListener("click", () => {
    history.replaceState(null, "", "#2d");
    show(false);
  });
  b3.addEventListener("click", () => {
    history.replaceState(null, "", "#3d");
    show(true);
  });
  window.addEventListener("hashchange", () => show(location.hash === "#3d"));
  show(location.hash === "#3d");
}
