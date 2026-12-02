// Runs one of the Fortran programs (fortran/<program>.f90) per message: {program, args, collect}.
// Each run is a fresh instance of the module, so main() starts from a clean state; each wasm is
// compiled once. Output lines are forwarded one by one, except lines starting with a prefix in
// `collect`, which are returned together with the 'done' message.
const FACTORIES = { lap_convergence: 'createLapConvergence', lap_field: 'createLapField' };
const compiled = {};

function load(program) {
  if (!(program in FACTORIES)) throw new Error(`unknown program ${program}`);
  if (!compiled[program]) {
    importScripts(`wasm/${program}.js`);
    compiled[program] = WebAssembly.compileStreaming(fetch(`wasm/${program}.wasm`));
  }
  return compiled[program];
}

self.onmessage = async (event) => {
  const { program, args = [], collect = [] } = event.data;
  const lines = [];
  try {
    const wasmModule = await load(program);
    const factory = self[FACTORIES[program]];
    await new Promise((resolve, reject) => {
      factory({
        arguments: args.map(String),
        print: (text) => {
          if (collect.some((prefix) => text.startsWith(prefix))) lines.push(text);
          else self.postMessage({ type: 'line', text });
        },
        printErr: (text) => self.postMessage({ type: 'line', text, stderr: true }),
        instantiateWasm(imports, success) {
          WebAssembly.instantiate(wasmModule, imports).then((instance) => success(instance, wasmModule), reject);
          return {};
        },
        onExit: (code) => (code === 0 ? resolve() : reject(new Error(`program exited with code ${code}`))),
        onAbort: (what) => reject(new Error(`aborted: ${what}`)),
      }).catch(reject);
    });
    self.postMessage({ type: 'done', program, args, lines });
  } catch (error) {
    self.postMessage({ type: 'error', program, args, message: String((error && error.message) || error) });
  }
};
