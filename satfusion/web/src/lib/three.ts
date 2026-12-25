import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";

export function createStage(host: HTMLElement, camera: [number, number, number], onFrame: (dt: number) => void) {
  const renderer = new THREE.WebGLRenderer({ antialias: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
  host.appendChild(renderer.domElement);
  const scene = new THREE.Scene();
  scene.background = new THREE.Color("#050b16");
  const cam = new THREE.PerspectiveCamera(42, 1, 0.01, 200);
  cam.position.set(...camera);
  const controls = new OrbitControls(cam, renderer.domElement);
  controls.enableDamping = true;
  const resize = () => {
    const w = host.clientWidth, h = host.clientHeight;
    renderer.setSize(w, h);
    cam.aspect = w / Math.max(h, 1);
    cam.updateProjectionMatrix();
  };
  const ro = new ResizeObserver(resize);
  ro.observe(host);
  resize();
  let last = performance.now();
  renderer.setAnimationLoop((now) => {
    const dt = Math.max(0, Math.min(0.1, (now - last) / 1000));
    last = now;
    onFrame(dt);
    controls.update();
    renderer.render(scene, cam);
  });
  return {
    scene,
    camera: cam,
    renderer,
    controls,
    dispose() {
      renderer.setAnimationLoop(null);
      ro.disconnect();
      controls.dispose();
      scene.traverse((o) => {
        const m = o as THREE.Mesh;
        m.geometry?.dispose();
        const mat = m.material as THREE.Material | THREE.Material[] | undefined;
        if (Array.isArray(mat)) mat.forEach((x) => x.dispose());
        else mat?.dispose();
      });
      renderer.dispose();
      renderer.domElement.remove();
    },
  };
}

const STOPS = [
  [48, 18, 59], [65, 105, 225], [30, 190, 215], [85, 225, 120], [215, 225, 55], [250, 150, 35], [185, 30, 10],
];

/** Compact rainbow ramp, t in [0, 1]; returns 0..1 RGB. */
export function ramp(t: number): [number, number, number] {
  const x = Math.min(0.9999, Math.max(0, t)) * (STOPS.length - 1);
  const i = Math.floor(x), f = x - i;
  return [0, 1, 2].map((k) => (STOPS[i][k] * (1 - f) + STOPS[i + 1][k] * f) / 255) as [number, number, number];
}
