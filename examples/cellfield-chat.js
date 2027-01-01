/* ES module. No network request except visible same-origin image/download links.
   getFileUrl(job,name) is provided by the authenticated host, not by the model. */
export function mountCellField(messageNode, packet, getFileUrl) {
  if (packet.schema !== "cellfield.chat.v1") throw Error("Unknown CellField message");
  const box=document.createElement("section");
  box.className="cellfield-message";
  box.style.cssText="font:14px/1.6 system-ui,sans-serif;max-width:820px;color:#183748;background:white;padding:16px;border:1px solid #d5e4e6;border-radius:12px";
  function item(tag,text,style=""){
    const node=document.createElement(tag);node.textContent=text;node.style.cssText=style;box.append(node);return node;
  }
  if(packet.kind==="assessment"){
    item("strong","建模前判断 · "+({candidate:"候选方案",needs_review:"需要复核",needs_input:"需要补充信息"}[packet.status]||"待确认"),"font-size:18px");
    for(const [k,v] of Object.entries(packet.indicators)) item("div",k+"　"+(Array.isArray(v)? v.map(x=>+x.toPrecision(5)).join(" – "):+v.toPrecision(5)));
    for(const c of packet.candidates) item("div",c.model+"　"+c.reason+"　"+c.backend,"color:#08645f;margin:6px 0");
    for(const s of [...packet.questions,...packet.cautions]) item("div",s,"color:#924510");
    for(const s of packet.next_steps) item("div",s);
    item("small","选型不代表达到目标精度，未启动场求解。");
  }else if(packet.calculated){
    if (!/^[0-9a-f]{32}$/.test(packet.job)) throw Error("Invalid job");
    function file(name){
      if(!/^[a-z0-9_]+\.[a-z0-9]+$/.test(name) || !packet.files.includes(name)) throw Error("Invalid file");
      const url=new URL(getFileUrl(packet.job,name),location.href);
      if(url.origin!==location.origin || !/^https?:$/.test(url.protocol))throw Error("Require authorized same-origin file URLs");
      return url.href;
    }
    item("strong",packet.title,"font-size:18px");
    item("div",packet.notice,"font-size:13px;color:#935821;margin:3px 0 12px");
    if(packet.image==="summary.png"){
      const im=item("img","","display:block;width:100%;height:auto");
      im.alt=packet.title+" 计算结果";im.src=file(packet.image);
    }
    for(const [k,v] of Object.entries(packet.metrics).slice(0,6)) item("div",k+"　"+Number(v.toPrecision(6)));
    const failed=Object.keys(packet.checks).filter(k=>!packet.checks[k]);
    if(failed.length)item("div","需复核　"+failed.join("、"),"color:#b14421");
    for(const s of packet.limits)item("div",s,"font-size:12px;color:#586c79;margin:5px 0");
    if(packet.model==="conduction")item("div","公开导热对标中的 0.01 K 跨软件阈值未通过。","color:#b14421");
    for(const name of packet.files){
      const a=item("a",name,"display:inline-block;color:#087974;margin:5px 13px 0 0");
      a.download=name;a.href=file(name);
    }
  }else{
    item("strong",packet.status==="needs_approval"?"请核对工程后确认":"请补充输入后再计算");
    for(const q of packet.questions)item("div",q);
    if(packet.status==="needs_approval")item("div",packet.digest,"font:12px monospace;overflow-wrap:anywhere");
  }
  messageNode.append(box);
  return box;
}
