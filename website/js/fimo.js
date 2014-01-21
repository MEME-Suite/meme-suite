
function register_component(name, component) {

}

function options_changed() {
  var output_pv = +($("output_pv").value);
  if (typeof output_pv !== "number" || isNaN(output_pv) || output_pv != 1e-4) return true;
  if ($("norc").checked) return true;
  return false;
}

function options_reset(evt) {
  stop_evt(evt);// stop propagation so the parent options doesn't collapse/expand
  if (!options_changed()) return;
  if (!confirm("Reset the advanced options to the defaults?")) return;
  $("output_pv").value = "1e-4";
  $("norc").checked = false;

}

