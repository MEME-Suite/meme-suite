
var sequences = null;
var control_sequences = null;
var motifs = null;

function register_component(id, element, controler) {
  "use strict";
  if (id == "sequences") {
    sequences = controler;
  } else if (id == "control_sequences") {
    control_sequences = controler;
  } else if (id == "motifs") {
    motifs = controler;
  }
}

function check() {
  "use strict";
  var alphabet;
  if (sequences != null) {
    if (!sequences.check()) return false;
    alphabet = sequences.get_alphabet();
  } else {
    alphabet = AlphType.DNA | AlphType.RNA | AlphType.PROTEIN;
  }
  if ($("generate_off").checked) {
    if (control_sequences != null && !control_sequences.check(alphabet)) return false;
  }
  if (motifs != null && !motifs.check(alphabet)) return false;
  if (!check_job_details()) return false;
  return true;
}

function fix_reset() {
  on_ch_generate();
}

function on_form_submit(evt) {
  if (!check()) {
    evt.preventDefault();
  }
}

function on_form_reset(evt) {
  window.setTimeout(function(evt) {
    fix_reset();
  }, 50);
}

function on_ch_generate() {
  $('control').style.display = $('generate_off').checked ? 'block' : 'none';
}

function on_ch_method() {
  var method_value = $('method').value;
  //$('scoring_area').style.display = /(fisher)/.test(method_value) ? 'block' : 'none';
}

function on_ch_scoring() {
  var scoring_value = $('scoring').value;
  $('hits_area').style.display = /(totalhits)/.test(scoring_value) ? 'block' : 'none';
}

function on_load() {
  // add listeners for the control generation mode
  $("generate_off").addEventListener("click", on_ch_generate, false);
  $("generate_on").addEventListener("click", on_ch_generate, false);
  // add listener to the form to check the fields before submit
  $("ame_form").addEventListener("submit", on_form_submit, false);
  $("ame_form").addEventListener("reset", on_form_reset, false);
  $("method").addEventListener("change", on_ch_method, false);
  $("scoring").addEventListener("change", on_ch_scoring, false);
  on_ch_scoring();
  on_ch_method();
}

// add a load
(function() {
  "use strict";
  window.addEventListener("load", function load(evt) {
    "use strict";
    window.removeEventListener("load", load, false);
    on_load();
  }, false);
})();
