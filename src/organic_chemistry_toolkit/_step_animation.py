"""Local, scrub-able electron motion using the worked answer's actual drawing."""

from pathlib import Path
import json
import os


_ESM = r"""
function render({model, el}) {
  el.innerHTML=`<div style="max-width:900px;margin:auto;background:#11273b;color:#f6fbff;padding:12px;border-radius:12px">
    <div style="display:flex;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:8px">
      <button type="button" style="background:#62e3c6;color:#102638;border:0;border-radius:6px;padding:9px 16px;cursor:pointer">Play transfer</button>
      <input type="range" aria-label="Transfer position" min="0" max="1000" value="0" style="flex:1;min-width:90px;accent-color:#62e3c6">
      <select aria-label="Transfer speed"><option value=".5">0.5×</option><option selected value="1">1×</option><option value="2">2×</option></select>
      <span></span>
    </div>
    <canvas width="1350" height="750" style="width:100%;display:block;border-radius:6px;background:white" role="img"></canvas>
    <div style="padding-top:8px" aria-live="polite"></div>
  </div>`;
  const canvas=el.querySelector("canvas"), c=canvas.getContext("2d"),
        play=el.querySelector("button"), slider=el.querySelector("input"),
        speed=el.querySelector("select"), status=el.querySelector("span"),
        caption=el.firstElementChild.lastElementChild;
  let raf=0, last=0, pos=0, scene, before, after, version=0;
  function pause(){
    cancelAnimationFrame(raf); raf=0;
    play.textContent=pos>=1?"Replay transfer":pos?"Resume transfer":"Play transfer";
  }
  function draw(){
    const t=Math.min(1,Math.max(0,(pos-.1)/.4));
    slider.value=Math.round(pos*1000);
    c.setTransform(canvas.width/scene.width,0,0,canvas.height/scene.height,0,0);
    c.clearRect(0,0,scene.width,scene.height);
    c.drawImage(pos>=.73?after:before,0,0);
    const text=pos>=.73?scene.result:t?scene.guide:"Which electrons move? Follow the gold sites.";
    if(caption.textContent!==text) caption.textContent=text;
    status.textContent=pos>=.73?"After transfer":scene.single?"Fishhooks · 1 e⁻ each":"Pairs · 2 e⁻ each";
    if(pos>=.73 || !t) return;
    scene.tracks.forEach(({start:[x,y],control:[u,v],end:[a,b],badge:[bx,by],color},i)=>{
      const s=1-t, h=s*x+t*u,k=s*y+t*v,px=s*h+t*(s*u+t*a),py=s*k+t*(s*v+t*b);
      const theta=Math.atan2(py-k,px-h), r=Math.min(13,Math.hypot(px-x,py-y)*.45);
      c.beginPath();c.moveTo(x,y);c.quadraticCurveTo(h,k,px,py);
      for(const d of scene.single?[.55]:[.55,-.55]){
        c.moveTo(px,py);c.lineTo(px-r*Math.cos(theta+d),py-r*Math.sin(theta+d));
      }
      c.lineCap="round";c.lineWidth=6;c.strokeStyle="white";c.stroke();
      c.lineWidth=3;c.strokeStyle=color;c.stroke();
      if(t>.55){
        c.beginPath();c.arc(bx,by,9,0,Math.PI*2);c.fillStyle="white";c.fill();c.lineWidth=1.5;c.stroke();
        c.fillStyle=color;c.textAlign="center";c.font="bold 13px sans-serif";c.fillText(i+1,bx,by+4);
      }
    });
  }
  function tick(now){
    pos=Math.min(1,pos+Math.max(0,now-last)*Number(speed.value)/5200); last=now; draw();
    if(pos===1) pause(); else raf=requestAnimationFrame(tick);
  }
  play.onclick=()=>{
    if(raf) return pause();
    if(pos===1) pos=0;
    last=performance.now(); play.textContent="Pause transfer";raf=requestAnimationFrame(tick);
  };
  slider.oninput=()=>{pos=Number(slider.value)/1000;pause();draw();};
  async function load(){
    const key=++version, data=model.get("scene");
    pos=0;pause();play.disabled=slider.disabled=true;
    c.resetTransform();c.clearRect(0,0,canvas.width,canvas.height);
    caption.textContent=status.textContent="";
    if(!data.image) return;
    const images=[data.image,data.after].map(src=>{
      const img=new Image();img.src="data:image/png;base64,"+src;return img;
    });
    try{await Promise.all(images.map(img=>img.decode()));}
    catch{if(version===key)caption.textContent="Frame unavailable. Use the worked drawings.";return;}
    if(key!==version)return;
    scene=data;[before,after]=images;
    canvas.setAttribute("aria-label",data.guide);
    play.disabled=slider.disabled=false;draw();
  }
  model.on("change:scene",load);load();
  return ()=>{version++;pause();model.off("change:scene",load);};
}
export default {render};
"""


def _animation():
    import anywidget
    import traitlets

    class Transfer(anywidget.AnyWidget):
        _esm = _ESM
        scene = traitlets.Dict().tag(sync=True)

    return Transfer()


def _movie(course, unit, row, number, rows=(), conditions=None, products=()):
    """Only load explicitly configured or checkout-local videos matching the active path."""
    from ._lecture_paths import _chapters, _lectures

    root = Path(__file__).resolve().parents[2]
    folder = Path(os.environ.get("OCTK_COURSE_VIDEOS", root/"examples"/"animations"/"course-videos"))
    lessons = [(c, u, r) for c, catalog in (("CHMB41", _chapters), ("CHMB42", _lectures))
               for u, group in catalog.items() for r in group]
    serial = lessons.index((course, unit, row))+1
    file = folder/f"{course}-{serial:03}-path-{number:02}.mp4"
    try:
        data = json.loads(file.with_suffix(".json").read_text("utf8"))
        if not isinstance(data, dict) or not file.is_file():
            return None
        if (data.get("file"), data.get("unit"), data.get("title"), data.get("notes")) != (
                file.name, unit, row[1], row[2].split("|")):
            return None
        if data.get("guides") != [s.arrow_guide for s in rows] or data.get("products") != list(products):
            return None
        if rows and (data.get("actions") != [s.action for s in rows] or data.get("conditions") != conditions):
            return None
        return file
    except (OSError, ValueError):
        return None


def _movie_button(w, file):
    """Read a single MP4 on demand. Never embed a whole library in notebook state."""
    button = w.Button(description="Watch path video", icon="film")
    box = w.VBox()

    def toggle(_):
        if box.children:
            box.children[0].close()
            box.children = ()
            button.description = "Watch path video"
            return
        try:
            video = w.Video(value=file.read_bytes(), format="mp4", autoplay=False, loop=False,
                            controls=True, layout=w.Layout(width="100%", max_width="960px"))
            box.children = (video,)
        except OSError:
            box.children = (w.HTML("Video unavailable. Check the local course-videos folder."),)
        button.description = "Hide path video"

    button.on_click(toggle)
    return w.VBox([button, box])
