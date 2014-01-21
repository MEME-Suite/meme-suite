
function register_component(name, component) {

}

function options_changed() {
  var pseudocount = +($("pseudocount").value);
  var motif_pv = +($("motif_pv").value);
  var spacing = +($("max_gap").value);
  var output_ev = +($("output_ev").value);
  if (typeof pseudocount !== "number" || isNaN(pseudocount) || pseudocount != 4) return true;
  if (typeof motif_pv !== "number" || isNaN(motif_pv) || motif_pv != 0.0005) return true;
  if (typeof spacing !== "number" || isNaN(spacing) || spacing != 50) return true;
  if (typeof output_ev !== "number" || isNaN(output_ev) || output_ev != 10.0) return true;
  return false;
}

function options_reset(evt) {
  stop_evt(evt);
  if (!options_changed()) return;
  if (!confirm("Reset the advanced options to the defaults?")) return;
  $("pseudocount").value = 4;
  $("motif_pv").value = 0.0005;
  $("max_gap").value = 50;
  $("output_ev").value = 10.0;

}

