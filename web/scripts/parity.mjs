import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
import {simulate} from '../lib/model.ts';

const fixture=JSON.parse(readFileSync(new URL('./parity.json',import.meta.url),'utf8'));
let worst=0;
for (const c of fixture.cases) {
  const predicted=simulate(c.initial,c.r,c.capacity,c.effects,c.fixed,c.arm,c.expected.length-1,c.law);
  assert.equal(predicted.length,c.expected.length);
  predicted.forEach(({volume},i)=>{
    const error=Math.abs(Math.log(volume/c.expected[i]));
    assert.ok(error<0.02,JSON.stringify({law:c.law,arm:c.arm,i,error}));
    worst=Math.max(worst,error);
  });
}
console.log(fixture.cases.length,"cases, maximum absolute log error",worst);
