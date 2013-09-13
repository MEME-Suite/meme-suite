
function register_component(name, component) {

}

function options_changed() {
  return false;
}

function options_reset() {

}

function on_ch_generate() {
  $('control_sequences').style.display = $('generate_off').checked ? 'block' : 'none';
}
