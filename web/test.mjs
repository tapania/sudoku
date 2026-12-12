// Run from the repository root with Node 18+ after building the CLI.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import vm from 'node:vm';

const html = readFileSync('index.html', 'utf8');
const script = id => html.split('<script id="' + id + '"')[1].split('</script>')[0].replace(/^[^>]*>/, '');
// Keep the worker's globals separate from the page globals, as in a browser.
const solver = vm.runInNewContext(script('solver') + '\nsolve', {atob, self:{}});
const model = vm.runInNewContext(script('model') +
    '\n({cells,six,cell,single,allowed,explain,presets,fits,inBand})');
const inputs = model.presets.map(p => p[2]);
for (const name of ['puzzles', 'edges', 'te3']) {
    const lines = readFileSync('data/'+name+'.tsv','utf8').trim().split('\n');
    inputs.push(...lines.map(line => line.split('\t').at(-1)));
}
for (const target of [26,32,40]) {
    const {puzzle, count} = solver({target});
    assert.equal(puzzle.filter(Boolean).length, target);
    assert.equal(count, 1);
    inputs.push(puzzle.join(''));
}
const cli = (...args) => execFileSync('./sudoku', args, {
    input: inputs.join('\n')+'\n', encoding:'utf8'
}).trim().split('\n');
const first = cli('--first'), both = cli();
let frames=0, splits=0, returns=0;
for (const [q, text] of inputs.entries()) {
    const puzzle = Array.from(text.replaceAll('.', '0'), Number);
    const {count,steps,clipped} = solver({puzzle});
    assert.equal(clipped,false);
    assert.equal(solver({puzzle,check:true}).count,count);
    assert.equal(both[q].split('\t')[0],['UNSAT','UNIQUE','MULTIPLE'][count],text);
    assert.equal(steps[0].kind,'start');
    assert.equal(steps.at(-1).kind,count ? 'done' : 'unsat');
    // The practice exercise should recover exactly the clue-initialized
    // lanes by reading the digit positions in ordinary Sudoku coordinates.
    for (const b of model.six) for (let d=1;d<=9;d++) {
        const clues=model.cells.filter(i=>puzzle[i]===d && model.inBand(i,b));
        const expected=model.six.filter(p=>clues.every(i=>model.fits(i,b,p)));
        assert.deepEqual(model.allowed(steps[0].raw,b,d),expected);
    }
    for (const [i,s] of steps.entries()) {
        const prev = steps[i-1] || s;
        const {b,d,title,body,tip} = model.explain(s,prev,puzzle,count,clipped);
        assert.ok(model.six.includes(b) && d>=1 && d<=9);
        assert.doesNotMatch(title+body+tip, /undefined|NaN/);
        assert.ok(s.pending>=0 && s.pending<=511);
        if (s.kind==='guess' || s.kind==='retry') {
            const parent = steps[s.parent];
            const original = model.allowed(parent.raw,s.band,s.digit);
            assert.ok(original.length>=2 && original.includes(s.lane));
            const chosen = model.allowed(s.raw,s.band,s.digit);
            if (s.kind==='guess') {
                assert.deepEqual([...chosen],[s.lane]);
                splits++;
            } else {
                assert.deepEqual(chosen, original.filter(p => p!==s.lane));
                returns++;
            }
            assert.equal(s.depth,parent.depth+1);
        }
        frames++;
    }
    if (count) {
        const raw=steps.at(-1).raw;
        const answer=model.cells.map(i=>model.single(model.cell(raw,i))).join('');
        assert.equal(answer,first[q].split('\t')[1],text);
        for (const b of model.six) for (let d=1;d<=9;d++)
            assert.equal(model.allowed(raw,b,d).length,1);
    }
}
assert.ok(splits>0 && returns>0);
console.log(inputs.length+' browser puzzles matched the C CLI. Checked '+frames+
    ' snapshots, '+splits+' trials and '+returns+' backtracks.');
