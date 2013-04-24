
function opts_changed() {
  if (!/^\s*0\.05\s*$/.test($("ethresh").value)) return true;
  if ($("nmotifs_enable").checked) return true;
  if ($("norc").checked) return true;
  return false;
}

function opts_reset(evt) {
  stop_evt(evt);
  if (!opts_changed()) return;
  if (!confirm("Reset the advanced options to the defaults?")) return;
  $("ethresh").value = 0.05;
  $("nmotifs_enable").checked = false;
  $("nmotifs").value = 10;
  $("nmotifs").disabled = true;
  $("norc").checked = false;
  toggle_class($('opts'), 'modified', false);
}

function opts_check() {
  var evalue = +($('ethresh').value);
  var nmotifs_enabled = $('nmotifs_enable').checked;
  var nmotifs = +($('nmotifs').value)
  if (typeof evalue !== "number" || isNaN(evalue) || evalue <= 0) {
    alert('Please input a number > 0 for the E-value threshold. ' +
        'A typical value would be "0.05" (without the quotes).\n');
    return false;
  }
  if (nmotifs_enabled && (typeof nmotifs !== "number" || isNaN(nmotifs) || nmotifs < 1)) {
    alert('Please input a whole number \u2265 1 for the motif count. ' +
        'A typical value would be 10.\n');
    return false;
  }
  return true;
}

function check() {
  "use strict";
  if (!$('use_pasted').checked) {
    if ($('sequences').value == '') {
      alert("Please input a file of FASTA formatted sequences.\n");
      return false;
    } else if ($('sequences').fasta_error) {
      alert("Please correct errors in the file of FASTA formatted sequences.");
      return false;
    } else if ($('sequences').fasta_warning) {
      if (!confirm("There are warnings for the file of FASTA formatted sequences. Continue anyway?")) {
        return false;
      }
    }
  } else {
    if ($('pasted_sequences').value == '') {
      alert("Please input FASTA formatted sequences.\n");
      return false;
    } else if ($('pasted_sequence').fasta_error) {
      alert("Please correct errors in the input FASTA formatted sequences.");
      return false;
    } else if ($('pasted_sequence').fasta_warning) {
      if (!confirm("There are warnings for the input FASTA formatted sequences. Continue anyway?")) {
        return false;
      }
    }
  }
  if ($('discr_on').checked) {
    if (!$('use_discr_pasted').checked) {
      if ($('discr_sequences').value == '') {
        alert("Please input a control file of FASTA formatted sequences.\n");
        return false;
      } else if ($('discr_sequences').fasta_error) {
        alert("Please correct errors in the control file of FASTA formatted sequences.");
        return false;
      } else if ($('discr_sequences').fasta_warning) {
        if (!confirm("There are warnings for the control file of FASTA formatted sequences. Continue anyway?")) {
          return false;
        }
      }
    } else {
      if ($('discr_pasted_sequences').value == '') {
        alert("Please input control FASTA formatted sequences.\n");
        return false;
      } else if ($('discr_pasted_sequence').fasta_error) {
        alert("Please correct errors in the input control FASTA formatted sequences.");
        return false;
      } else if ($('discr_pasted_sequence').fasta_warning) {
        if (!confirm("There are warnings for the input control FASTA formatted sequences. Continue anyway?")) {
          return false;
        }
      }
    }
  }
  var email = $('email').value;
  var email_confirm = $('email_confirm').value;
  if (email.indexOf("@") === -1) {
    alert("Please input an email to send the job details to.\n");
    return false;
  }
  if (email != email_confirm) {
    alert("The confirmation email does not match. Please check the email entered.\n");
    return false;
  }
  return opts_check();
}
function pasted_sequences_enable(enable) {
  $('sequences').disabled = enable;
  $('pasted_sequences').style.display = (enable ? 'block' : 'none');
}

function discr_pasted_sequences_enable(enable) {
  $('discr_sequences').disabled = enable;
  $('discr_pasted_sequences').style.display = (enable ? 'block' : 'none');
}

function on_page_show() {
  pasted_sequences_enable($('use_pasted').checked);
  discr_pasted_sequences_enable($('use_discr_pasted').checked);
  toggle_class($('opts'), 'expanded', opts_changed());
  $("nmotifs").disabled = !$("nmotifs_enable").checked;
  $('discr_sequences_area').style.display = ($('discr_on').checked ? 'block' : 'none');

}

function on_form_submit() {
  return check();
}

function on_form_reset() {
  pos_file = $("sequences");
  pos_text = $("pasted_sequences");
  neg_file = $("discr_sequences");
  neg_text = $("discr_pasted_sequences");
  setTimeout(function() {
    if ("fireEvent" in pos_file) {
      pos_file.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      pos_file.dispatchEvent(evt);
    }
    if ("fireEvent" in pos_text) {
      pos_text.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      pos_text.dispatchEvent(evt);
    }
    if ("fireEvent" in neg_file) {
      neg_file.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      neg_file.dispatchEvent(evt);
    }
    if ("fireEvent" in neg_text) {
      neg_text.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      neg_text.dispatchEvent(evt);
    }
    pasted_sequences_enable($('use_pasted').checked);
    discr_pasted_sequences_enable($('use_discr_pasted').checked);
    toggle_class($('opts'), 'expanded', opts_changed());
    $("nmotifs").disabled = !$("nmotifs_enable").checked;
    $('discr_sequences_area').style.display = ($('discr_on').checked ? 'block' : 'none');
  }, 100);
  return true;
}

function on_ch_discr() {
  $('discr_sequences_area').style.display = ($('discr_on').checked ? 'block' : 'none');
}

function setup_fasta_checks() {
  var pos_file, pos_text, pos_data, neg_file, neg_text, neg_data, handler;
  pos_file = $("sequences");
  pos_text = $("pasted_sequences");
  neg_file = $("discr_sequences");
  neg_text = $("discr_pasted_sequences");
  data = {"dna": true, "protein": false};
  setup_fasta_debug(pos_file, data);
  setup_fasta_debug(pos_text, data);
  setup_fasta_debug(neg_file, data); 
  setup_fasta_debug(neg_text, data);
}
