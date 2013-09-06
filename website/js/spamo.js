
function register_component(name, component) {

}

function options_changed() {
  if ($('dumpseqs').checked) return true;
  return false;
}

function options_reset() {
  $('dumpseqs').checked = false;
}

