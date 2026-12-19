"use client";

import {useEffect, useRef, useState} from "react";
import type {ResultData} from "../lib/model";
import overview from "../public/data/results_summary.json";

type Loaded = {Component: typeof import("./story").default; result: ResultData};
const cache = new Map<string,Loaded>();

export default function LazyStory(){
  const anchor=useRef<HTMLDivElement>(null);
  const [ready,setReady]=useState(false);
  const [tag,setTag]=useState(overview.primary);
  const [loaded,setLoaded]=useState<Loaded>();
  const [error,setError]=useState(false);
  const [retry,setRetry]=useState(0);
  const initial=useRef(true);
  useEffect(()=>{
    const onHash=()=>{if(location.hash && location.hash!=="#top") setReady(true)};
    onHash();
    window.addEventListener("hashchange",onHash);
    const observer=new IntersectionObserver(entries=>{
      if(entries[0]?.isIntersecting){setReady(true);observer.disconnect()}
    },{rootMargin:"0px"});
    if(anchor.current) observer.observe(anchor.current);
    return ()=>{observer.disconnect();window.removeEventListener("hashchange",onHash)};
  },[]);
  useEffect(()=>{
    if(!ready)return;
    const controller=new AbortController();
    setError(false);
    const cached=cache.get(tag);
    if(cached){setLoaded(cached);return}
    setLoaded(undefined);
    Promise.all([import("./story"),fetch("/data/cohorts/"+tag+".json",{signal:controller.signal})])
      .then(async ([mod,response])=>{
        if(!response.ok) throw Error("Cohort unavailable");
        const result:ResultData=await response.json();
        if(result.provenance.cohort_tag!==tag)throw Error("Cohort mismatch");
        if(!controller.signal.aborted){
          const row={Component:mod.default,result};
          cache.set(tag,row);setLoaded(row)
        }
      }).catch(()=>{if(!controller.signal.aborted)setError(true)});
    return ()=>controller.abort();
  },[tag,ready,retry]);
  useEffect(()=>{
    if(loaded&&initial.current){
      initial.current=false;
      if(location.hash && location.hash!=="#top") document.getElementById(location.hash.slice(1))?.scrollIntoView();
    }
  },[loaded]);
  return <div ref={anchor}>
    <div className="content cohort-choice" id="data"><span className="eyebrow">Study population</span>
      <div className="tab-list" role="group" aria-label="Choose cohort">{overview.comparison.map(row=>
        <button type="button" key={row.tag} aria-pressed={tag===row.tag} onClick={()=>setTag(row.tag)}>{row.label} · {row.role}</button>)}</div>
    </div>
    {loaded && loaded.result.provenance.cohort_tag===tag ? <loaded.Component results={loaded.result} key={tag}/> :
      <div className="load-state" role="status">{error?<button type="button" onClick={()=>setRetry(n=>n+1)}>Could not load cohort. Retry</button>:"Loading observations and model fits…"}</div>}
  </div>;
}
