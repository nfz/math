"use strict";
const fs=require("fs"), vm=require("vm"), path=require("path");
const html=fs.readFileSync(path.join(__dirname,"../profile.html"),"utf8");
const script=html.split("<script>")[1].split("</script>")[0];
const elements={};
const get=id=>elements[id]??(elements[id]={value:"",addEventListener(){},setAttribute(){}});
get("seq").value="0, 0, 2, 3, 3, 4, 5, 6"; get("pick").value=7;
get("far").value="1000000000000";get("order").value="4";
const context={document:{getElementById:get,querySelectorAll:()=>[]}};
vm.createContext(context);
vm.runInContext(script,context);
function check(ok,msg){if(!ok)throw Error(msg);}
check(get("base").textContent==="17,829","order-four new bound");
check(get("explain").textContent.includes("124,808"),"four-factor seven copies");
check(get("farresult").textContent.includes("750,000,000,000"),"trillion copies");
get("order").value="3";context.refresh();
check(get("base").textContent==="1,481,435,980,994,749,089,543","order-three exact");
check(get("limit").textContent.endsWith("= 3/4"),"exact limit");
get("order").value="compact";context.refresh();
check(get("base").textContent==="3,893,905","order-three compact example");
check(get("explain").textContent.includes("27,257,340"),"three-factor seven copies");
check(get("shape").textContent.includes("3,893,952"),"order-three shape");
check(get("lookup").hidden&&get("limit").textContent.includes("≤"),"compact must hide long horizon");
check(context.buildProfile([0,1,2,2,3,3]).error,"illegal prefix");
check(context.buildProfile([0,0,0]).base===1n,"zero prefix");
let count=0,farTests=0;
for(let a=0;a<=8;a++)for(let b=0;b<=8;b++)for(let c=0;c<=8;c++)for(let d=0;d<=8;d++){
  const seq=[0,a,b,c,d], model=context.buildProfile(seq,3);
  const valid=b>=a&&c>=2*a&&c>=b&&d>=c&&d>=a+b;
  check(valid===!model.error,"incorrect five-term predicate");
  if(!valid)continue;
  count++;
  const four=context.buildProfile(seq,4),small=context.buildProfile(seq,"compact");
  check(model.shape.length===3&&four.shape.length===4,"incorrect order");
  for(const x of [model,four,small]) {
    check(JSON.stringify(model.plans)===JSON.stringify(x.plans),"different gains");
    if(x.items.length) {
      check(x.R>BigInt(x.L*x.B)&&x.shape.every(v=>v>=x.base),"unsafe repetition");
      check(x.N===x.R*BigInt(x.T.reduce((a,b)=>a+b,0)),"partner size");
    }
    check(x.base>0,"positive subrank");
  }
  const direct=[0];
  for(let i=1;i<=80;i++){
    direct.push(Math.max(direct[i-1],...seq.slice(0,i).map((v,j)=>v+direct[i-j-1])));
    check(context.futureExcess(model,BigInt(i))===BigInt(direct[i]),"large-index rule");
    farTests++;
  }
  for(let i=1;i<=seq.length;i++){
    const plan=model.plans[i];
    check(plan.reduce((t,j)=>t+model.items[j].k,0)<=i,"capacity");
    check(plan.reduce((t,j)=>t+model.items[j].h,0)===seq[i-1],"profit");
  }
}
for (const [n,raw] of [[2,"0,1,1,2"],[7,"0 0 2 3 3 4 5 6"],[3,"0，0，0"],[1,"0"]]){
 get("pick").value=n;get("seq").value=raw;context.refresh();
 check(!get("results").hidden&&get("chart").innerHTML.includes("<rect"),"empty view");
}
for(const raw of ["0,1,0","","1","0,-1","0,15,1001","0.1","0,1,hello"]){
 get("seq").value=raw;context.refresh();check(get("results").hidden,"unrejected input");
}
get("order").value="3";
const large=Array.from({length:40},(_,i)=>i<20?0:981+i-20);
const big=context.buildProfile(large,3);
check(big.N>BigInt(Number.MAX_SAFE_INTEGER),"size stress test too small");
get("pick").value=40;get("seq").value=large.join(",");context.refresh();
check(get("explain").textContent.includes((40n*big.base+1000n).toLocaleString("en-US")),"lost precision");
get("seq").value="0 1";get("far").value="9".repeat(80);context.refresh();
const far=10n**80n-1n;
check(get("farresult").textContent.includes((far/2n).toLocaleString("en-US")),"80-digit copies");
for(const invalid of ["0","-1","5.3","9".repeat(81)]){
 get("far").value=invalid;context.lookup();check(get("farresult").textContent.includes("80 位"),"invalid number");
}
console.log(JSON.stringify({three_and_four_identical:true,large_total:(40n*big.base+1000n).toString(),
  five_term_inputs:9**4,realizable:count,dom_stub_valid:4,dom_stub_invalid:7,
  offset_recurrence_cases:farTests,large_index_digits:80},null,2));
