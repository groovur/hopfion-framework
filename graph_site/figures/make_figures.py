#!/usr/bin/env python3
"""Figures for the graph site.  Run:  python3.11 graph_site/figures/make_figures.py

Writes PNGs and stand-alone 3D/2D viewer pages into graph_site/site/fig/, plus fig/manifest.json, which
graph_site/build.py reads to put a figure strip on each layer page (PNG thumbnail -> viewer page).
Reads only saved solver output; runs no solver. Viewer style follows papers/src_paper16/hopfion_viewer.html
(three.js 0.168 from unpkg, dark scene, colour = n direction blended with density, optional directional arrows).
Field data are embedded in each viewer page (base64 float32), so the pages work from file:// without a server.
Deterministic: same inputs give the same files (matplotlib metadata stripped).
"""
import base64
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                                      # noqa: E402
import numpy as np                                                   # noqa: E402
from scipy.interpolate import RegularGridInterpolator                # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SITE = os.path.join(os.path.dirname(HERE), 'site')
FIG = os.path.join(SITE, 'fig')
ROOT = os.path.dirname(os.path.dirname(HERE))
SP1 = os.path.join(ROOT, 'papers', 'src_paper1')
os.makedirs(FIG, exist_ok=True)
PHI = (1 + 5 ** 0.5) / 2
BG, GOLD = '#03030e', '#F5E642'
plt.rcParams.update({'figure.facecolor': BG, 'axes.facecolor': BG, 'savefig.facecolor': BG, 'text.color': '#e0e0f0',
                     'axes.labelcolor': '#c8c8e0', 'xtick.color': '#9999bb', 'ytick.color': '#9999bb',
                     'axes.edgecolor': '#444466', 'font.size': 10})
written = []


def save_png(fig, name):
    fig.savefig(os.path.join(FIG, name), dpi=130, bbox_inches='tight', metadata={'Software': None})
    plt.close(fig)
    written.append(name)


def write(name, text):
    path = os.path.join(FIG, name)
    old = open(path, encoding='utf-8').read() if os.path.exists(path) else None
    if old != text:
        open(path, 'w', encoding='utf-8').write(text)
    written.append(name)


def b64(a):
    return base64.b64encode(np.ascontiguousarray(a, dtype='<f4').tobytes()).decode()


# ====================================================================== shared viewer shell (style of the paper-16 viewer)
SHELL_HEAD = """<!DOCTYPE html>
<html lang="en"><head><meta charset="UTF-8"/><meta name="viewport" content="width=device-width,initial-scale=1.0"/>
<title>%TITLE%</title>
<style>
*{margin:0;padding:0;box-sizing:border-box}
body{background:#03030e;font-family:Georgia,serif;overflow:hidden;color:#e0e0f0}
canvas{display:block}
#ui{position:absolute;top:14px;left:14px;z-index:10;display:flex;flex-direction:column;gap:8px;max-width:300px;
  max-height:calc(100vh - 28px);overflow-y:auto}
.panel{background:rgba(4,4,18,0.88);border:1px solid #ffffff1a;border-radius:9px;padding:11px 14px;font-size:11.5px;line-height:1.7}
.panel h2{font-size:13px;color:#F5E642;margin-bottom:4px;font-weight:normal}
.panel .sub{color:#8888aa;font-size:10.5px;line-height:1.5}
.stat{display:flex;justify-content:space-between;color:#aaaacc;gap:10px}.stat span{color:#F5E642}
.divider{border-top:1px solid #ffffff18;margin:6px 0}
.row{display:flex;align-items:center;gap:8px;margin:2px 0}.lb{color:#aaaacc;font-size:11px;flex:1}
.vl{color:#F5E642;font-size:11px;min-width:40px;text-align:right}
input[type=range]{width:100%;accent-color:#F5E642}
label.tg{display:flex;align-items:center;gap:7px;color:#aaaacc;font-size:11px;cursor:pointer}
button,select{background:rgba(4,4,18,0.9);border:1px solid #F5E64255;color:#F5E642;border-radius:6px;padding:3px 9px;
  font-family:inherit;font-size:11px;cursor:pointer}
a{color:#9fc4ff}
#hint{position:absolute;bottom:12px;left:50%;transform:translateX(-50%);font-size:10.5px;color:#777799;
  background:rgba(4,4,18,0.8);padding:4px 12px;border-radius:6px}
@media (max-width:640px){#ui{max-width:calc(100vw - 28px)}}
</style></head><body>
"""
IMPORTMAP = """<script type="importmap">
{"imports":{"three":"https://unpkg.com/three@0.168.0/build/three.module.js",
            "three/addons/":"https://unpkg.com/three@0.168.0/examples/jsm/"}}
</script>
"""
SCENE_JS = """
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
const scene = new THREE.Scene(); scene.background = new THREE.Color(0x03030e);
const camera = new THREE.PerspectiveCamera(50, innerWidth/innerHeight, 0.01, 500); camera.position.set(%CAM%);
const renderer = new THREE.WebGLRenderer({antialias:true}); renderer.setSize(innerWidth, innerHeight);
renderer.setPixelRatio(Math.min(devicePixelRatio, 2)); document.body.appendChild(renderer.domElement);
const orb = new OrbitControls(camera, renderer.domElement); orb.enableDamping = true; orb.dampingFactor = 0.05;
scene.add(new THREE.AmbientLight(0x8899cc, .5)); const sun = new THREE.DirectionalLight(0xfff5e8, 1.1); sun.position.set(8,14,6); scene.add(sun);
(()=>{const a=[];for(let i=0;i<1500;i++)a.push((Math.random()-.5)*300,(Math.random()-.5)*300,(Math.random()-.5)*300);
const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.Float32BufferAttribute(a,3));
scene.add(new THREE.Points(g,new THREE.PointsMaterial({color:0xffffff,size:.06,transparent:true,opacity:.22})));})();
let autoRotate = true; const world = new THREE.Group(); scene.add(world);
renderer.domElement.addEventListener('pointerdown', ()=>{autoRotate=false;});
addEventListener('resize', ()=>{camera.aspect=innerWidth/innerHeight;camera.updateProjectionMatrix();renderer.setSize(innerWidth,innerHeight);});
(function animate(){requestAnimationFrame(animate);orb.update();if(autoRotate)world.rotation.y+=0.0015;renderer.render(scene,camera);})();
function disposeGroup(g){while(g.children.length){const o=g.children.pop();o.geometry?.dispose();o.material?.dispose();}}
function hueRGB(h){const c=new THREE.Color();c.setHSL(((h%1)+1)%1,0.75,0.58);return [c.r,c.g,c.b];}
"""


# ====================================================================== layer 4: Hopf fibration, two tubes, golden torus
def hopf_png():
    fig = plt.figure(figsize=(6.4, 6.0))
    ax = fig.add_subplot(111, projection='3d', facecolor=BG)
    t = np.linspace(0, 2 * np.pi, 300)
    for eta, alpha in ((np.arcsin(1 / PHI), 1.0), (0.35, 0.55), (1.15, 0.55)):
        for k, pb in enumerate(np.linspace(0, 2 * np.pi, 16, endpoint=False)):
            x1, x2 = np.cos(eta) * np.cos(t), np.cos(eta) * np.sin(t)
            x3, x4 = np.sin(eta) * np.cos(t + pb), np.sin(eta) * np.sin(t + pb)
            X, Y, Z = x1 / (1 - x4), x2 / (1 - x4), x3 / (1 - x4)
            m = np.sqrt(X ** 2 + Y ** 2 + Z ** 2) < 7
            ax.plot(np.where(m, X, np.nan), np.where(m, Y, np.nan), np.where(m, Z, np.nan),
                    color=plt.cm.hsv(k / 16), lw=1.1 if alpha == 1 else 0.6, alpha=alpha)
    ax.plot(np.cos(t), np.sin(t), 0 * t, color=GOLD, lw=2.2)                 # inner core (z2 = 0)
    ax.plot(0 * t[:2], 0 * t[:2], [-4, 4], color='#44ddbb', lw=2.2)          # outer core (z1 = 0): the axis
    ax.set_xlim(-3, 3); ax.set_ylim(-3, 3); ax.set_zlim(-3, 3); ax.set_axis_off(); ax.view_init(24, 35)
    ax.set_title('Hopf fibres on three level tori (bright: sin η₀ = 1/φ)\ngold: inner core z₂ = 0   teal: outer core z₁ = 0',
                 color='#e0e0f0', fontsize=10)
    save_png(fig, 'hopf_fibration.png')


HOPF_HTML = SHELL_HEAD.replace('%TITLE%', 'The vortex: Hopf structure') + """
<div id="ui">
 <div class="panel"><h2>The vortex: Hopf structure and its smoke ring</h2>
  <div class="sub">Layer 3. Each circle is a Hopf fibre: the preimage of one point of S² under the Hopf map, projected
  stereographically from S³. Fibres never meet, and any two are linked once. The fibres of one level torus η = η₀ bound the inner
  solid tube (around the core z₂ = 0, gold) and the complementary outer tube (around z₁ = 0, the axis, teal).
  <a href="../layer04.html">← layer 4</a></div>
  <div class="divider"></div>
  <div class="row"><span class="lb">level η₀</span><span class="vl" id="etav"></span></div>
  <input type="range" id="eta" min="0.04" max="1.53" step="0.001" value="0.6662"/>
  <div class="row"><button id="gold">golden torus: sin η₀ = 1/φ</button><button id="cliff">Clifford: η₀ = π/4</button></div>
  <div class="row"><span class="lb">fibres on the torus</span><span class="vl" id="nfv">24</span></div>
  <input type="range" id="nf" min="4" max="72" step="1" value="24"/>
  <div class="divider"></div>
  <div class="stat">inner fraction sin²η₀ <span id="fin"></span></div>
  <div class="stat">outer fraction cos²η₀ <span id="fout"></span></div>
  <div class="stat">inner / outer <span id="rat"></span></div>
  <div class="stat">tube / ring radius = sin η₀ <span id="ar"></span></div>
  <div class="sub" id="goldnote"></div>
  <div class="divider"></div>
  <label class="tg"><input type="checkbox" id="surf" checked> level-torus surface</label>
  <label class="tg"><input type="checkbox" id="nest" checked> fibres on nested tori</label>
  <label class="tg"><input type="checkbox" id="cores" checked> the two cores</label>
  <label class="tg"><input type="checkbox" id="comp"> golden companion circles (radius φρ)</label>
  <div class="divider"></div>
  <label class="tg"><input type="checkbox" id="smoke" checked> smoke ring: the energy profile</label>
  <select id="sds"></select>
  <div class="row"><span class="lb">energy density</span><select id="sw"><option value="k">J₂iso (FN E₂, kern)</option><option value="j">J₄</option></select></div>
  <div class="row"><span class="lb">points</span><span class="vl" id="snv"></span></div>
  <input type="range" id="sn" min="1" max="5" step="1" value="3"/>
  <div class="sub">The vortex is the Hopf structure; the smoke ring is its density-feedback energy profile (layer 11,
  <code>hopfion_is_vortex_profile_is_smoke_ring</code>). The profile is scaled so its core circle (f = π at r = R₀) lies on the
  vortex's inner core (gold); points are drawn ∝ the chosen energy density.</div>
  <div class="sub">Companion circles: for a circle of radius ρ, a rotate-and-shrink chain with ratio r = 1/φ started at
  distance φρ from its centre has its endpoint locus on that circle (layer 14). The companion circle (radius φρ, same plane and centre)
  is where such starting points lie. This draws the identity on every fibre; it is not a field result.</div>
 </div>
</div>
<div id="hint">drag to rotate · scroll to zoom</div>
""" + IMPORTMAP + """<script type="module">
""" + SCENE_JS.replace('%CAM%', '6,4,7') + """
const PHI=(1+Math.sqrt(5))/2; const fibreG=new THREE.Group(), surfG=new THREE.Group(), coreG=new THREE.Group(), compG=new THREE.Group(), smokeG=new THREE.Group();
world.add(fibreG, surfG, coreG, compG, smokeG);
const SMOKE = %SMOKE%;
function dec(s){const b=atob(s),u=new Uint8Array(b.length);for(let i=0;i<b.length;i++)u[i]=b.charCodeAt(i);return new Float32Array(u.buffer);}
for(const d of SMOKE){d.K=dec(d.k);d.J=dec(d.j);}
const sds=document.getElementById('sds'); for(const d of SMOKE){const o=document.createElement('option');o.value=d.key;o.textContent=d.label;sds.appendChild(o);}
function buildSmoke(){disposeGroup(smokeG); if(!document.getElementById('smoke').checked||!SMOKE.length)return;
 const d=SMOKE.find(x=>x.key===sds.value)||SMOKE[0], A=document.getElementById('sw').value==='k'?d.K:d.J, mx=document.getElementById('sw').value==='k'?d.kmax:d.jmax;
 const n=d.n, L=d.L, s=1/d.R0, N=[5000,12000,25000,45000,80000][+document.getElementById('sn').value-1]; const pos=[],col=[]; let placed=0;
 for(let t=0;t<N*60&&placed<N;t++){const i=Math.floor(Math.random()*n),j=Math.floor(Math.random()*n); const v=A[i*n+j];
  if(Math.random()>v/mx)continue; const r=(i+Math.random()-0.5)/(n-1)*L, z=(j+Math.random()-0.5)/(n-1)*L*(Math.random()<0.5?-1:1);
  if(r<0)continue; const az=Math.random()*2*Math.PI, dn=Math.min(1,v/mx);
  pos.push(r*Math.cos(az)*s, z*s, r*Math.sin(az)*s); col.push(1.0*dn+0.25, 0.55*dn+0.1, 0.12*dn); placed++;}
 const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.Float32BufferAttribute(pos,3));g.setAttribute('color',new THREE.Float32BufferAttribute(col,3));
 smokeG.add(new THREE.Points(g,new THREE.PointsMaterial({vertexColors:true,size:.03,transparent:true,opacity:.55,depthWrite:false,blending:THREE.AdditiveBlending})));
 document.getElementById('snv').textContent=(N/1000)+'k';}
for(const id of ['smoke','sds','sw','sn'])document.getElementById(id).addEventListener('input',buildSmoke);
function s3(eta,t,pb){const x1=Math.cos(eta)*Math.cos(t),x2=Math.cos(eta)*Math.sin(t),x3=Math.sin(eta)*Math.cos(t+pb),x4=Math.sin(eta)*Math.sin(t+pb);
 const d=1-x4; return new THREE.Vector3(x1/d, x3/d, x2/d);}      // three.js y-up: the S^3 x3 direction (the outer core) is vertical
function fibre(eta,pb,n){const p=[];for(let i=0;i<=n;i++){p.push(s3(eta,2*Math.PI*i/n,pb));}return p;}
function circleFrom3(a,b,c){const ab=b.clone().sub(a), ac=c.clone().sub(a), nrm=ab.clone().cross(ac);
 const d=2*nrm.lengthSq(); if(d<1e-12) return null;
 const ctr=a.clone().add(nrm.clone().cross(ab).multiplyScalar(ac.lengthSq()).add(ac.clone().cross(nrm).multiplyScalar(ab.lengthSq())).multiplyScalar(1/d));
 return {c:ctr, r:ctr.distanceTo(a), n:nrm.normalize()};}
function lineFrom(pts,col,op){const g=new THREE.BufferGeometry().setFromPoints(pts);
 return new THREE.Line(g,new THREE.LineBasicMaterial({color:new THREE.Color(...col),transparent:true,opacity:op}));}
function build(){
 disposeGroup(fibreG); disposeGroup(surfG); disposeGroup(compG);
 const eta=+document.getElementById('eta').value, nf=+document.getElementById('nf').value;
 const MAXR=40;
 for(let k=0;k<nf;k++){const pb=2*Math.PI*k/nf; const pts=fibre(eta,pb,400).filter(v=>v.length()<MAXR);
  fibreG.add(lineFrom(pts,hueRGB(k/nf),0.95));
  if(document.getElementById('comp').checked){const ci=circleFrom3(s3(eta,0.3,pb),s3(eta,2.4,pb),s3(eta,4.4,pb));
   if(ci&&ci.r*PHI<MAXR){const u=new THREE.Vector3().randomDirection(); u.sub(ci.n.clone().multiplyScalar(u.dot(ci.n))).normalize();
    const v=ci.n.clone().cross(u); const p=[]; for(let i=0;i<=160;i++){const a=2*Math.PI*i/160;
     p.push(ci.c.clone().add(u.clone().multiplyScalar(PHI*ci.r*Math.cos(a))).add(v.clone().multiplyScalar(PHI*ci.r*Math.sin(a))));}
    compG.add(lineFrom(p,hueRGB(k/nf),0.35));}}}
 if(document.getElementById('nest').checked){for(const e2 of [0.22,0.45,0.95,1.2,1.38]){if(Math.abs(e2-eta)<0.05)continue;
  for(let k=0;k<10;k++){const pts=fibre(e2,2*Math.PI*k/10+0.17,300).filter(v=>v.length()<MAXR);fibreG.add(lineFrom(pts,hueRGB(k/10),0.22));}}}
 if(document.getElementById('surf').checked){const NU=160,NV=80,pos=[],idx=[];
  for(let i=0;i<=NU;i++)for(let j=0;j<=NV;j++){const v=s3(eta,2*Math.PI*i/NU,2*Math.PI*j/NV);pos.push(v.x,v.y,v.z);}
  for(let i=0;i<NU;i++)for(let j=0;j<NV;j++){const a=i*(NV+1)+j,b=a+NV+1;idx.push(a,b,a+1,b,b+1,a+1);}
  const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.Float32BufferAttribute(pos,3));g.setIndex(idx);g.computeVertexNormals();
  surfG.add(new THREE.Mesh(g,new THREE.MeshPhongMaterial({color:0x6a7bd8,transparent:true,opacity:0.16,side:THREE.DoubleSide,depthWrite:false})));}
 const s=Math.sin(eta),c=Math.cos(eta);
 document.getElementById('etav').textContent=eta.toFixed(4);
 document.getElementById('fin').textContent=(s*s).toFixed(5); document.getElementById('fout').textContent=(c*c).toFixed(5);
 document.getElementById('rat').textContent=(s*s/(c*c)).toFixed(5); document.getElementById('ar').textContent=s.toFixed(5);
 document.getElementById('goldnote').textContent = Math.abs(s-1/PHI)<2e-3 ?
  'At sin η₀ = 1/φ: inner = 1/φ² = 0.38197, outer = 1/φ = 0.61803, inner/outer = 1/φ; the two add to 1 by r² + r = 1, the identity that closes the layer-14 circle.' : '';
 document.getElementById('nfv').textContent=nf;}
(function cores(){const p=[];for(let i=0;i<=200;i++){const a=2*Math.PI*i/200;p.push(new THREE.Vector3(Math.cos(a),0,Math.sin(a)));}
 coreG.add(new THREE.Mesh(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(p,true),200,0.025,8,true),new THREE.MeshBasicMaterial({color:0xF5E642})));
 coreG.add(new THREE.Mesh(new THREE.CylinderGeometry(0.025,0.025,60,8),new THREE.MeshBasicMaterial({color:0x44ddbb})));})();
for(const id of ['eta','nf','surf','nest','comp'])document.getElementById(id).addEventListener('input',build);
document.getElementById('cores').addEventListener('input',e=>{coreG.visible=e.target.checked;});
document.getElementById('gold').onclick=()=>{document.getElementById('eta').value=Math.asin(1/PHI).toFixed(4);build();};
document.getElementById('cliff').onclick=()=>{document.getElementById('eta').value=(Math.PI/4).toFixed(4);build();};
build(); buildSmoke();
</script></body></html>
"""


# ====================================================================== layers 11/12: axisymmetric torus fields -> 3D
def resample(f, r, z, L=9.0, n=181):
    """f on the solver's (r, z >= 0) nodes -> uniform n x n grid on [0, L]^2 (bilinear)."""
    g = np.linspace(0, L, n)
    it = RegularGridInterpolator((r, z), f, bounds_error=False, fill_value=0.0)
    R, Z = np.meshgrid(g, g, indexing='ij')
    return g, it(np.stack([R, Z], -1))


def j4_density(f, g, R0, m=None):
    """Unweighted FN J4 density F^2: exact [m.(m_r x m_z)]^2 + |grad m3|^2/r^2 for equivariant m(r,z),
    or sin^2 f |grad f x grad Phi|^2 in Paper I's fixed-phase (f, R0) ansatz."""
    h = g[1] - g[0]
    R, Z = np.meshgrid(g, g, indexing='ij')
    rs = np.where(R > 0, R, h / 2)
    if m is not None:
        mr = np.stack([np.gradient(m[k], h, axis=0) for k in range(3)])
        mz = np.stack([np.gradient(m[k], h, axis=1) for k in range(3)])
        Frz = (m * np.cross(mr, mz, axis=0)).sum(0)
        return Frz ** 2 + (mr[2] ** 2 + mz[2] ** 2) / rs ** 2
    fr, fz = np.gradient(f, h, h)
    D = (R - R0) ** 2 + Z ** 2 + 1e-12
    chir, chiz = -Z / D, (R - R0) / D                                 # chi = atan2(z, r - R0)
    cross = (fr * chiz - fz * chir) ** 2 + (fr ** 2 + fz ** 2) / rs ** 2
    return np.sin(f) ** 2 * cross


def kern_density(f, r, z, R0, m=None):
    """Isotropic gradient energy density |dn|^2 on grid (r, z)."""
    Rg, Zg = np.meshgrid(r, z, indexing='ij')
    rs = np.where(Rg > 0, Rg, r[1] / 2)
    if m is not None:
        mr = np.stack([np.gradient(m[k], r, axis=0) for k in range(3)])
        mz = np.stack([np.gradient(m[k], z, axis=1) for k in range(3)])
        return (mr ** 2).sum(0) + (mz ** 2).sum(0) + (m[0] ** 2 + m[1] ** 2) / rs ** 2
    fr, fz = np.gradient(f, r, z)
    D0 = (Rg - R0) ** 2 + Zg ** 2 + 1e-12
    return fr ** 2 + fz ** 2 + np.sin(f) ** 2 * (1 / D0 + 1 / rs ** 2)


def load_fields():
    out = []
    p = os.path.join(SP1, 'data', 'axi_s2_p4_0_vphi_N256.npz')
    if os.path.exists(p):
        d = np.load(p)
        info = json.loads(str(d['info']))
        m_arr = d['m']
        f_arr = np.arccos(np.clip(m_arr[2], -1.0, 1.0))
        out.append(dict(key='equivariant256', label='Equivariant m(r,z), 256² unweighted J₄ (V ≈ φ)',
                        f=f_arr, m=m_arr, r=d['r'], z=d['z'], R0=float(info['R_core']),
                        stats={'β (at λ = φ⁶)': f"{info['beta']:.4f}", 'R_core / R_E': f"{info['R_core']:.3f} / {info['R_E']:.3f}",
                               'V = J₂iso,fb / J₂a': f"{info['V']:.5f} (φ = {PHI:.5f})",
                               'J₄ / J₂a': f"{info['J4_over_J2a']:.5f} (−0.69% vs LSC)",
                               'Derrick residual': f"{info['D']:+.1e}", 'Hopf charge Q': f"{info['Q']:+.5f}",
                               '3D stability (m=0..5)': 'linear local minimum (note (oo))'},
                        note='Exact SO(2)-equivariant m(r, z) in S² solver (two_tube_axi_s2.py, 256², unweighted J₄ = ∫ F², '
                             'free poloidal phase, no core pin, no f penalty). Smooth to O(h²) with max(β g²) = 1.12; '
                             'linearly stable in full 3D across m = 0..5 (two_tube_axi_stability.py, note (oo)). '
                             'Inputs μ = 3 − φ, λ = φ⁶ from Paper I, not graph-derived.'))
    p = os.path.join(SP1, 'f_fb_beta0.45200.npy')                     # byte-identical to the old hopfion_saddle_profile.npy
    if os.path.exists(p):
        f = np.load(p); h = 0.12
        out.append(dict(key='snapshot878', label='Old saddle snapshot (Paper I, step 878)', f=f, m=None, r=h * (np.arange(256) + 0.5),
                        z=h * np.arange(256), R0=3.0,
                        stats={'source': 'E_geom flow, no feedback', 'pin': 'f(R₀, 0) = π', 'grid': '256², h = 0.12',
                               'J₄ / J₂a (weighted)': '0.2272', 's_opt (plain μ)': '1.0008'},
                        note='The profile deposited as f_fb_beta0.45200.npy = hopfion_saddle_profile.npy: the step of an '
                             'E_geom = (J₂a + μ J₂iso) J₄ flow where s_opt crosses 1 (layer 12, snapshot_stationarity). The '
                             'stripes are the solver\'s even/odd sublattice (checkerboard) structure, kept as stored.'))
    return out


def torus_png(F):
    """Paper I's panels and orientation (z across, r up), on each field's NATIVE grid (no resampling), equal axes."""
    fig, axs = plt.subplots(len(F), 3, figsize=(13.5, 4.3 * len(F)), squeeze=False)
    for row, d in zip(axs, F):
        f, m_arr, r, z, R0 = d['f'], d.get('m'), d['r'], d['z'], d['R0']
        mr_ = r <= 10.5; f, r = f[mr_], r[mr_]; mz_ = z <= 8.5; f, z = f[:, mz_], z[mz_]
        if m_arr is not None:
            m_arr = m_arr[:, mr_, :][:, :, mz_]
        kern = kern_density(f, r, z, R0, m=m_arr)
        mir = lambda a: np.concatenate([a[:, :0:-1], a], 1)
        zz = np.concatenate([-z[:0:-1], z])
        panels = ((mir(f), 'f(r, z)', 'magma', 0, np.pi),
                  (mir(kern), '|∇n|²  (isotropic gradient density)', 'inferno', 0, np.percentile(kern, 99)),
                  (mir(np.sin(f) ** 4 * kern), 'sin⁴f |∇n|²  (J₂a two-tube overlap integrand)', 'inferno', 0,
                   np.percentile(np.sin(f) ** 4 * kern, 99)))
        for k_, (ax, (A, title, cmap, lo, hi)) in enumerate(zip(row, panels)):
            # same colour scales as Paper I's figure script (fn_hopfion_plot.py): linear for f, PowerNorm(0.4) for energies
            from matplotlib.colors import Normalize, PowerNorm
            nrm = Normalize(lo, hi) if k_ == 0 else PowerNorm(gamma=0.4, vmin=0, vmax=hi)
            im = ax.pcolormesh(zz, r, A, cmap=cmap, norm=nrm, shading='nearest')
            ax.contour(zz, r, mir(f), levels=[np.pi / 2], colors=['#44ddbb'], linewidths=1.2)
            ax.plot([0], [R0], '+', color='white', ms=10)
            ax.set_aspect('equal'); ax.set_xlim(-6.5, 6.5); ax.set_ylim(0, 9.5); ax.set_xlabel('z'); ax.set_ylabel('r')
            ax.set_title(title, fontsize=9)
            fig.colorbar(im, ax=ax, fraction=0.035)
        row[0].set_title(f"{d['label']}\nf(r, z); teal: f = π/2 tube", fontsize=9)
    fig.tight_layout()
    save_png(fig, 'torus_fields.png')


def resample_m(m_arr, r, z, L=10.0, n=181):
    g = np.linspace(0, L, n)
    R, Z = np.meshgrid(g, g, indexing='ij')
    pts = np.stack([R, Z], -1)
    out = np.stack([RegularGridInterpolator((r, z), m_arr[k], bounds_error=False, fill_value=(1.0 if k == 2 else 0.0))(pts) for k in range(3)])
    out /= np.sqrt((out * out).sum(0, keepdims=True)).clip(1e-12)
    return g, out


def torus_html(F):
    data = []
    for d in F:
        if d.get('m') is not None:
            g, mr = resample_m(d['m'], d['r'], d['z'], L=10.0, n=181)
            f = np.arccos(np.clip(mr[2], -1.0, 1.0))
            rho = j4_density(f, g, d['R0'], m=mr)
        else:
            g, f = resample(d['f'], d['r'], d['z'], L=10.0, n=181)
            rho = j4_density(f, g, d['R0'])
        cs = plt.contour(g, g, f.T, levels=[np.pi / 2]); plt.close('all')
        paths = [p for p in cs.allsegs[0] if len(p) > 4]
        tube = max(paths, key=len).tolist() if paths else []
        data.append(dict(key=d['key'], label=d['label'], n=len(g), L=float(g[-1]), R0=d['R0'], f=b64(f), rho=b64(rho),
                         rhomax=float(np.percentile(rho, 99.9)), tube=[[round(x, 4), round(y, 4)] for x, y in tube],
                         stats=d['stats'], note=d['note']))
    return SHELL_HEAD.replace('%TITLE%', 'The smoke ring: energy profile') + """
<div id="ui">
 <div class="panel"><h2>The smoke ring: the energy profile in 3D</h2>
  <div class="sub">Layers 11 and 12. The solver stores one profile f(r, z) (layer 11: one profile carries both tubes). It is spun
  into 3D as n = (sin f cos Φ, sin f sin Φ, cos f), Φ = χ + φ, χ = atan2(z, r − R₀), with f even in z. Points are drawn with
  probability ∝ the J₄ density; colour = direction of n blended with density (as in the paper-16 viewer).
  <a href="../layer11.html">layer 11</a> · <a href="../layer12.html">layer 12</a></div>
  <div class="divider"></div>
  <select id="ds"></select>
  <div id="stats"></div><div class="sub" id="note"></div>
  <div class="divider"></div>
  <div class="row"><span class="lb">points</span><span class="vl" id="npv"></span></div>
  <input type="range" id="np" min="1" max="6" step="1" value="4"/>
  <div class="row"><span class="lb">density threshold</span><span class="vl" id="thv"></span></div>
  <input type="range" id="th" min="0" max="95" step="1" value="0"/>
  <label class="tg"><input type="checkbox" id="arrows"> directional arrows (along n)</label>
  <div class="row"><span class="lb">arrow length</span><span class="vl" id="alv"></span></div>
  <input type="range" id="al" min="1" max="10" step="1" value="3"/>
  <label class="tg"><input type="checkbox" id="tube" checked> tube surface f = π/2</label>
  <label class="tg"><input type="checkbox" id="half"> cut away half (see the cross-section)</label>
 </div>
</div>
<div id="hint">drag to rotate · scroll to zoom · colour = n direction × density</div>
""" + IMPORTMAP + """<script type="module">
""" + SCENE_JS.replace('%CAM%', '9,6,10') + """
const DATA = """ + json.dumps(data, ensure_ascii=False) + """;
function dec(s){const b=atob(s),u=new Uint8Array(b.length);for(let i=0;i<b.length;i++)u[i]=b.charCodeAt(i);return new Float32Array(u.buffer);}
for(const d of DATA){d.F=dec(d.f);d.RHO=dec(d.rho);}
const COUNTS=[10000,30000,60000,100000,160000,250000]; let cur=DATA[0];
const cloudG=new THREE.Group(), tubeG=new THREE.Group(); world.add(cloudG,tubeG);
function particleColor(nx,ny,nz,dn){const ph=Math.atan2(ny,nx),hue=(ph+Math.PI)/(2*Math.PI);
 return [Math.max(0,dn*1.3+0.15*(1-dn)*Math.cos(hue*Math.PI*2)),Math.max(0,dn*0.75+0.10*(1-dn)*Math.cos(hue*Math.PI*2+2.1)),
         Math.max(0,dn*0.05+0.25*(1-dn)*Math.cos(hue*Math.PI*2+4.2))];}
function interp(A,n,L,r,z){const x=r/L*(n-1),y=Math.abs(z)/L*(n-1);if(x>=n-1||y>=n-1)return 0;
 const i=Math.floor(x),j=Math.floor(y),u=x-i,v=y-j;
 return A[i*n+j]*(1-u)*(1-v)+A[(i+1)*n+j]*u*(1-v)+A[i*n+j+1]*(1-u)*v+A[(i+1)*n+j+1]*u*v;}
function build(){
 disposeGroup(cloudG); const d=cur, n=d.n, L=d.L, N=COUNTS[+document.getElementById('np').value-1];
 const th=+document.getElementById('th').value/100*d.rhomax, arrows=document.getElementById('arrows').checked;
 const half=document.getElementById('half').checked, al=+document.getElementById('al').value*0.05;
 const pos=[],col=[]; let placed=0;
 for(let k=0;k<N*40&&placed<N;k++){const i=Math.floor(Math.random()*n),j=Math.floor(Math.random()*n);
  const rho=d.RHO[i*n+j]; if(rho<th||Math.random()>rho/d.rhomax*1.05)continue;
  const r=(i+Math.random()-0.5)/(n-1)*L, z=(j+Math.random()-0.5)/(n-1)*L*(Math.random()<0.5?-1:1), az=Math.random()*2*Math.PI;
  if(r<0)continue; const x=r*Math.cos(az), y=r*Math.sin(az); if(half&&y<0)continue;
  const f=interp(d.F,n,L,r,z), Phi=Math.atan2(z,r-d.R0)+az;
  const nx=Math.sin(f)*Math.cos(Phi), ny=Math.sin(f)*Math.sin(Phi), nz=Math.cos(f);
  const dn=Math.min(1,rho/d.rhomax), c=particleColor(nx,ny,nz,dn);
  if(arrows){pos.push(x-nx*al,z-nz*al,y-ny*al,x+nx*al,z+nz*al,y+ny*al);col.push(c[0]*.2,c[1]*.2,c[2]*.2,...c);}
  else{pos.push(x,z,y);col.push(...c);} placed++;}
 const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.Float32BufferAttribute(pos,3));
 g.setAttribute('color',new THREE.Float32BufferAttribute(col,3));
 cloudG.add(arrows?new THREE.LineSegments(g,new THREE.LineBasicMaterial({vertexColors:true,transparent:true,opacity:.85,depthWrite:false,blending:THREE.AdditiveBlending}))
  :new THREE.Points(g,new THREE.PointsMaterial({vertexColors:true,size:.07,transparent:true,opacity:.85,depthWrite:false,blending:THREE.AdditiveBlending})));
 document.getElementById('npv').textContent=(N/1000)+'k'; document.getElementById('thv').textContent=document.getElementById('th').value+'%';
 document.getElementById('alv').textContent=al.toFixed(2);
 disposeGroup(tubeG);
 if(document.getElementById('tube').checked&&d.tube.length){const pts=d.tube.map(p=>new THREE.Vector2(p[0],p[1]));
  const mir=[...pts].reverse().map(p=>new THREE.Vector2(p.x,-p.y)); const prof=pts.concat(mir);
  const geo=new THREE.LatheGeometry(prof,128,0,half?Math.PI:2*Math.PI); geo.rotateY(half?Math.PI/2:0);
  tubeG.add(new THREE.Mesh(geo,new THREE.MeshPhongMaterial({color:0x44ddbb,transparent:true,opacity:0.18,side:THREE.DoubleSide,depthWrite:false})));}}
function select(k){cur=DATA.find(d=>d.key===k);
 document.getElementById('stats').innerHTML=Object.entries(cur.stats).map(([a,b])=>`<div class="stat">${a} <span>${b}</span></div>`).join('');
 document.getElementById('note').textContent=cur.note; build();}
const ds=document.getElementById('ds'); for(const d of DATA){const o=document.createElement('option');o.value=d.key;o.textContent=d.label;ds.appendChild(o);}
ds.addEventListener('change',e=>select(e.target.value));
for(const id of ['np','arrows','tube','half'])document.getElementById(id).addEventListener('input',build);
let tt=null; for(const id of ['th','al'])document.getElementById(id).addEventListener('input',()=>{clearTimeout(tt);tt=setTimeout(build,250);});
select(DATA[0].key);
</script></body></html>
"""


# ====================================================================== layer 14: the rotate-and-shrink circle (2D)
def locus_png():
    fig, ax = plt.subplots(figsize=(5.6, 5.6))
    r, th = 1 / PHI, 0.9
    P, d = 0j, 1 + 1j
    for k in range(18):
        q = P + d / (1 + 1j) * np.array([0, 1, 1 + 1j, 1j, 0])          # square whose diagonal is the step d
        ax.fill(q.real, q.imag, color=plt.cm.viridis(k / 18), alpha=0.35, lw=0.8, ec='#cfe')
        P, d = P + d, d * r * np.exp(1j * th)
    t = np.linspace(0, 2 * np.pi, 400)
    c, R = (1 + 1j) / (1 - r ** 2), abs(1 + 1j) * r / (1 - r ** 2)
    ax.plot((c + R * np.exp(1j * t)).real, (c + R * np.exp(1j * t)).imag, color='#e0e0f0', lw=1)
    P = (1 + 1j) / (1 - r * np.exp(1j * th))
    ax.plot([P.real], [P.imag], 'o', color=GOLD, ms=8)
    ax.plot([0, c.real], [0, c.imag], '--', color='#7788aa', lw=0.8)
    ax.set_aspect('equal'); ax.set_axis_off()
    ax.set_title('Rotate-and-shrink chain, r = 1/φ: endpoint locus |P − φ d₀| = |d₀|', fontsize=10)
    save_png(fig, 'circle_locus.png')


LOCUS_HTML = SHELL_HEAD.replace('%TITLE%', 'Rotate-and-shrink circle') + """
<div id="ui">
 <div class="panel"><h2>The rotate-and-shrink circle</h2>
  <div class="sub">Layer 14, <code>circle_locus_selects_inverse_phi</code>. Each square is the previous one scaled by r and rotated
  by θ; the chain ends at P = d₀/(1 − r e^{iθ}). As θ varies, P traces the circle with centre d₀/(1 − r²) and radius
  |d₀| r/(1 − r²). The radius equals the first step |d₀| iff r² + r = 1, i.e. r = 1/φ, and then the centre is φ d₀.
  <a href="../layer14.html">← layer 14</a></div>
  <div class="divider"></div>
  <div class="row"><span class="lb">ratio r</span><span class="vl" id="rv"></span></div>
  <input type="range" id="r" min="0.2" max="0.9" step="0.0005" value="0.618034"/>
  <div class="row"><span class="lb">rotation θ</span><span class="vl" id="tv"></span></div>
  <input type="range" id="t" min="0" max="6.2832" step="0.001" value="0.9"/>
  <div class="row"><button id="g">r = 1/φ</button><button id="gt">θ = π/5: golden triangle</button><button id="play">animate θ</button></div>
  <div class="divider"></div>
  <div class="stat">centre / d₀ = 1/(1 − r²) <span id="cv"></span></div>
  <div class="stat">radius / |d₀| = r/(1 − r²) <span id="Rv"></span></div>
  <div class="stat">start → centre / radius <span id="sv"></span></div>
  <div class="sub" id="gn"></div>
  <label class="tg"><input type="checkbox" id="tri" checked> triangle start–centre–endpoint</label>
  <div class="stat">start → endpoint |P| / |d₀| <span id="pv"></span></div>
  <label class="tg"><input type="checkbox" id="comp" checked> companion circle about the centre through the start (radius φ|d₀| at r = 1/φ)</label>
 </div>
</div>
<canvas id="c"></canvas>
<script>
const PHI=(1+Math.sqrt(5))/2, cv=document.getElementById('c'), ctx=cv.getContext('2d'); let play=false;
function size(){cv.width=innerWidth*devicePixelRatio;cv.height=innerHeight*devicePixelRatio;cv.style.width=innerWidth+'px';cv.style.height=innerHeight+'px';}
addEventListener('resize',()=>{size();draw();}); size();
function draw(){
 const r=+document.getElementById('r').value, th=+document.getElementById('t').value, W=cv.width, H=cv.height;
 const S=Math.min(W,H)/ (2.2*(1/(1-r*r)+r/(1-r*r))+1.5), ox=W*0.42-S*0.5, oy=H*0.62;
 const X=x=>ox+S*x, Y=y=>oy-S*y;
 ctx.fillStyle='#03030e';ctx.fillRect(0,0,W,H);
 const d0x=1,d0y=1, cx=d0x/(1-r*r), cy=d0y/(1-r*r), R=Math.hypot(d0x,d0y)*r/(1-r*r);
 ctx.strokeStyle='#cfd2e8';ctx.lineWidth=1.2*devicePixelRatio;ctx.beginPath();ctx.arc(X(cx),Y(cy),R*S,0,2*Math.PI);ctx.stroke();
 if(document.getElementById('comp').checked){ctx.strokeStyle='#F5E64266';ctx.setLineDash([6,6]);ctx.beginPath();
  ctx.arc(X(cx),Y(cy),Math.hypot(cx,cy)*S,0,2*Math.PI);ctx.stroke();ctx.setLineDash([]);}
 ctx.strokeStyle='#7788aa';ctx.setLineDash([4,5]);ctx.beginPath();ctx.moveTo(X(0),Y(0));ctx.lineTo(X(cx),Y(cy));ctx.stroke();ctx.setLineDash([]);
 // chain of squares: side vector s_k = d0 rotated -45deg scaled, each next = previous * r e^{i th}
 let px=0,py=0, sx=1, sy=0;  // square side so that its diagonal is d0 = (1,1)
 for(let k=0;k<40;k++){const qx=-sy,qy=sx; const pts=[[px,py],[px+sx,py+sy],[px+sx+qx,py+sy+qy],[px+qx,py+qy]];
  const a=Math.max(0.08,1-k/14); ctx.fillStyle=k==0?'rgba(200,160,60,0.30)':`rgba(110,170,190,${0.25*a})`;
  ctx.strokeStyle=k==0?'#d8b04a':`rgba(170,220,230,${a})`; ctx.beginPath(); pts.forEach((p,i)=>i?ctx.lineTo(X(p[0]),Y(p[1])):ctx.moveTo(X(p[0]),Y(p[1])));
  ctx.closePath(); ctx.fill(); ctx.stroke();
  const nx=px+sx+qx, ny=py+sy+qy; const c=Math.cos(th)*r, s=Math.sin(th)*r; const tx=sx*c-sy*s, ty=sx*s+sy*c; px=nx;py=ny;sx=tx;sy=ty;
  if(Math.hypot(sx,sy)*S<0.3)break;}
 const den=(1-r*Math.cos(th))**2+(r*Math.sin(th))**2, Px=(d0x*(1-r*Math.cos(th))-d0y*r*Math.sin(th))/den, Py=(d0y*(1-r*Math.cos(th))+d0x*r*Math.sin(th))/den;
 if(document.getElementById('tri').checked){const gold=Math.abs(r-1/PHI)<1e-3&&Math.abs(th-Math.PI/5)<2e-3;
  ctx.strokeStyle=gold?'#F5E642':'#ff8833aa';ctx.fillStyle=gold?'rgba(245,230,66,0.10)':'rgba(255,136,51,0.06)';ctx.lineWidth=(gold?2:1.2)*devicePixelRatio;
  ctx.beginPath();ctx.moveTo(X(0),Y(0));ctx.lineTo(X(cx),Y(cy));ctx.lineTo(X(Px),Y(Py));ctx.closePath();ctx.fill();ctx.stroke();ctx.lineWidth=1.2*devicePixelRatio;}
 ctx.fillStyle='#F5E642';ctx.beginPath();ctx.arc(X(Px),Y(Py),6*devicePixelRatio,0,2*Math.PI);ctx.fill();
 ctx.fillStyle='#9aa';ctx.beginPath();ctx.arc(X(0),Y(0),4*devicePixelRatio,0,2*Math.PI);ctx.fill();
 document.getElementById('rv').textContent=r.toFixed(5); document.getElementById('tv').textContent=th.toFixed(3);
 document.getElementById('cv').textContent=(1/(1-r*r)).toFixed(5); document.getElementById('Rv').textContent=(r/(1-r*r)).toFixed(5);
 document.getElementById('sv').textContent=(1/r).toFixed(5);
 const Pm=Math.hypot(Px,Py)/Math.SQRT2; document.getElementById('pv').textContent=Pm.toFixed(5);
 if(Math.abs(r-1/PHI)<1e-3&&Math.abs(th-Math.PI/5)<2e-3){document.getElementById('gn').textContent='θ = π/5, r = 1/φ (step w = q/φ, q = e^{iπ/5}): |P| = φ|d₀|, so start, centre and endpoint form the golden triangle (sides φ, φ, 1; apex π/5 at the start); the chain turns once in exactly 10 steps, w¹⁰ = φ⁻¹⁰.';return;}
 document.getElementById('gn').textContent=Math.abs(r-1/PHI)<1e-3?'r = 1/φ: centre = φ d₀ = 1.61803 d₀, radius = |d₀|; nearest and farthest points of the circle from the start are |d₀|/φ and φ²|d₀|.':'';}
for(const id of ['r','t','comp','tri'])document.getElementById(id).addEventListener('input',draw);
document.getElementById('gt').onclick=()=>{document.getElementById('r').value=1/PHI;document.getElementById('t').value=Math.PI/5;play=false;draw();};
document.getElementById('g').onclick=()=>{document.getElementById('r').value=1/PHI;draw();};
document.getElementById('play').onclick=()=>{play=!play;};
(function loop(){if(play){const t=document.getElementById('t');t.value=((+t.value+0.006)%6.2832).toFixed(4);draw();}requestAnimationFrame(loop);})();
draw();
</script></body></html>
"""

# ====================================================================== write everything + manifest
F = load_fields()


def smoke_data(F, n=141):
    out = []
    for d in F:
        if d.get('m') is not None:
            g, mr = resample_m(d['m'], d['r'], d['z'], L=10.0, n=n)
            f = np.arccos(np.clip(mr[2], -1.0, 1.0))
            kern = kern_density(f, g, g, d['R0'], m=mr)
            j4 = j4_density(f, g, d['R0'], m=mr)
        else:
            g, f = resample(d['f'], d['r'], d['z'], L=10.0, n=n)
            kern = kern_density(f, g, g, d['R0'])
            j4 = j4_density(f, g, d['R0'])
        out.append(dict(key=d['key'], label=d['label'], n=n, L=float(g[-1]), R0=d['R0'], k=b64(kern), j=b64(j4),
                        kmax=float(np.percentile(kern, 99.8)), jmax=float(np.percentile(j4, 99.8))))
    return out


hopf_png()
write('hopf_fibration.html', HOPF_HTML.replace('%SMOKE%', json.dumps(smoke_data(F), ensure_ascii=False)))
VORTEX = [dict(png='fig/hopf_fibration.png', html='fig/hopf_fibration.html',
                     caption='The vortex: Hopf fibres on nested level tori, the inner core (gold) and outer core (teal). The 3D viewer '
                             'overlays the smoke ring (the energy profile, layer 11) on the vortex, sets the level $\\eta_0$, shows the inner '
                             'and outer tube fractions $\\sin^2\\eta_0$ and $\\cos^2\\eta_0$ ($1/\\varphi^2$ and $1/\\varphi$ at '
                             '$\\sin\\eta_0=1/\\varphi$), and can draw the golden companion circle of every fibre.')]
manifest = {
    'layer14': [dict(png='fig/circle_locus.png', html='fig/circle_locus.html',
                     caption='The rotate-and-shrink chain and its endpoint circle (circle_locus_selects_inverse_phi). The viewer varies '
                             '$r$ and $\\theta$; at $r=1/\\varphi$ the locus has radius $|d_0|$ and centre $\\varphi d_0$, and at '
                             '$\\theta=\\pi/5$ start, centre and endpoint form the golden triangle.')],
}
if F:
    torus_png(F)
    write('torus_field.html', torus_html(F))
    cap = ('The smoke ring: energy profiles $f(r,z)$ in Paper I\'s panels and orientation ($z$ across, $r$ up; equal axes; native '
           'grid, no resampling): $f$ with the $f=\\pi/2$ tube, the isotropic gradient density $|\\nabla\\mathbf n|^2$, and the '
           '$J_{2a}$ two-tube overlap integrand $\\sin^4 f |\\nabla\\mathbf n|^2$. Rows: '
           + '; '.join(d['label'] for d in F) + '. The top row is the smooth, 3D-stable 256² equivariant $\\mathbf m(r,z)\\in S^2$ '
           'soliton with unweighted $J_4=\\int F^2$ and free poloidal phase (two_tube_axi_s2.py, notes (nn)–(oo)); the second row is '
           'Paper I\'s historical step-878 checkerboard snapshot for comparison.')
    for key in ('layer11', 'layer12'):
        manifest[key] = [dict(png='fig/torus_fields.png', html='fig/torus_field.html', caption=cap)] + VORTEX
locus_png()
write('circle_locus.html', LOCUS_HTML)
write('manifest.json', json.dumps(manifest, indent=1, ensure_ascii=False))
print('wrote', sorted(set(written)))
