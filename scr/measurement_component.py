"""Click-to-select geometry measurement viewer (Streamlit components v2)."""
import streamlit as st

JS = r"""
export default function({data,parentElement,setStateValue,state}) { const root=parentElement.querySelector('.measure-viewer');
 const info=parentElement.querySelector('.measure-status');
 if(!root)return;
 const selected=Array.isArray(state?.selected)?state.selected.filter(i=>i>=0&&i<data.atoms.length).slice(0,data.count):[];
 if(root._viewer){try{sessionStorage.setItem(data.cameraKey,JSON.stringify(root._viewer.getView()));}catch(e){}}
 root.replaceChildren();
 function status(){info.textContent=selected.length?('Selected in order: '+selected.map(i=>`${data.atoms[i].elem}${i+1}`).join(' → ')+` (${selected.length}/${data.count})`):`Click ${data.count} atoms in order. Click a selected atom to remove it.`;}
 status();
 function build(){
  if(!window.$3Dmol){info.textContent='3Dmol.js unavailable';return;}
  const v=$3Dmol.createViewer(root,{backgroundColor:data.bg,antialias:true});root._viewer=v;
  const xyz = [String(data.atoms.length),'GaussVue geometry',...data.atoms.map(a => `${a.elem} ${a.x} ${a.y} ${a.z}`)].join('\n') + '\n';
  const m = v.addModel(xyz, 'xyz');
  const styles=data.style==='Stick'?{stick:{radius:0.16}}:data.style==='Sphere'?{sphere:{scale:0.32}}:data.style==='Line'?{line:{linewidth:2}}:{stick:{radius:0.14},sphere:{scale:0.27}};
  function highlight(){v.removeAllLabels();v.setStyle({},styles);selected.forEach((idx,i)=>{
    v.addStyle({index:idx},{sphere:{radius:0.42,color:'#facc15'}});
    const a=data.atoms[idx];v.addLabel(String(i+1),{position:{x:a.x,y:a.y+0.5,z:a.z},fontColor:'#111827',backgroundColor:'#fde68a',fontSize:15,inFront:true});
  });v.render();}
  v.setClickable({},true,atom=>{const idx=atom.index;const old=selected.indexOf(idx);
    if(old>=0)selected.splice(old,1);else {if(selected.length>=data.count)selected.shift();selected.push(idx);}
    status();highlight();setStateValue('selected', selected.slice());
  });
  v.zoomTo();try{const saved=JSON.parse(sessionStorage.getItem(data.cameraKey)||'null');if(saved)v.setView(saved);}catch(e){}
  const save=()=>{try{sessionStorage.setItem(data.cameraKey,JSON.stringify(v.getView()));}catch(e){}};
  root.addEventListener('pointerup',save);root.addEventListener('wheel',save);root.addEventListener('touchend',save);
  highlight();const ro=new ResizeObserver(()=>v.resize());ro.observe(root);
  return ()=>{ro.disconnect();v.clear();};
 }
 if(window.$3Dmol)return build();
 const script=document.createElement('script');script.src='https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.5.5/3Dmol-min.js';script.onload=build;
 script.onerror=()=>{info.textContent='3Dmol.js could not load';};document.head.appendChild(script);
}
"""
MEASUREMENT_PICKER = st.components.v2.component(
    'gaussvue_measurement_picker',
    html='<div class="measure-viewer"></div><div class="measure-status"></div>',
    css="""
    .measure-viewer {
        width: 100%;
        height: 530px;
        border-radius: 14px;
        overflow: hidden;
    }
    .measure-status {
        padding: 8px 12px;
        font-size: 14px;
    }
    """,
    js=JS,
)
