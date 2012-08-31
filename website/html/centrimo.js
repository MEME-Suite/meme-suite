var vis_ids = [];

function $(id) {
  return document.getElementById(id);
}

function on_page_show() {
  pasted_sequences_enable($('use_pasted').checked);
  discr_pasted_sequences_enable($('use_discr_pasted').checked);
  upload_secondaries_enable($('motif_db').value == 'upload');
  update_discr();
  $("max_window").disabled = !$("use_max_window").checked;
  toggle_class($('adv_opts'), 'expanded', adv_changed());
}

function on_form_submit() {
  return check();
}

function on_form_reset() {
  setTimeout(on_page_show, 50);
  return true;
}

function on_ch_db() {
  upload_secondaries_enable($('motif_db').value == 'upload');
}

function upload_secondaries_enable(enable) {
  $('db_upload_div').style.display = (enable ? 'block' : 'none');
}

function pasted_sequences_enable(enable) {
  $('sequences').disabled = enable;
  $('pasted_sequences').style.display = (enable ? 'block' : 'none');
}

function update_discr() {
  var enable;
  enable = $('negs_always').checked || $('discr_on').checked;
  $('discr_sequences_area').style.display = (enable ? 'block' : 'none');
}

function discr_pasted_sequences_enable(enable) {
  $('discr_sequences').disabled = enable;
  $('discr_pasted_sequences').style.display = (enable ? 'block' : 'none');
}

function check() {
  if (!$('use_pasted').checked) {
    if ($('sequences').value == '') {
      alert("Please input a file of FASTA formatted sequences.\n");
      return false;
    }
  } else {
    if ($('pasted_sequences').value == '') {
      alert("Please input FASTA formatted sequences.\n");
      return false;
    }
  }
  if ($("discr_on").checked || $("negs_always").checked) {
    if (!$('use_discr_pasted').checked) {
      if ($('discr_sequences').value == '') {
        alert("Please input a file of FASTA formatted sequences for the comparative set.\n");
        return false;
      }
    } else {
      if ($('discr_pasted_sequences').value == '') {
        alert("Please input FASTA formatted sequences for the comparative set.\n");
        return false;
      }
    }
  }
  if ($('motif_db').value == 'upload') {
    if ($('db_upload').value == '') {
      alert("Please input a secondary motif file.\n");
      return false;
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
  return adv_check();
}

function adv_check() {
  var min_score, use_max_window, max_window, ethresh;
  min_score = +$("min_score").value;
  if (typeof min_score !== "number" || isNaN(min_score)) {
    alert('Please input a number for the minimum score threshold. ' +
        'A typical value would be "5" (without the quotes).\n');
    return false;
  }
  use_max_window = $("use_max_window").checked;
  if (use_max_window) {
    max_window = +$("max_window").value;
    if (typeof max_window !== "number" || isNaN(max_window) || max_window <= 0) {
      alert('Please input a whole number \u2265 1 for the maximum bin size. ' +
          'A typical value would be "200" (without the quotes).\n');
      return false;
    }
  }
  ethresh = +$("ethresh").value;
  if (typeof ethresh !== "number" || isNaN(ethresh) || ethresh <= 0) {
    alert('Please input a number > 0 for the E-value threshold. ' +
        'A typical value would be "10" (without the quotes).\n');
    return false;
  }
  return true;
}

function adv_changed() {
  if (!$("strands_both").checked) return true;
  if (!/^\s*5\s*$/.test($("min_score").value)) return true;
  if ($("opt_score").checked) return true;
  if ($("use_max_window").checked) return true;
  if (!/^\s*10\s*$/.test($("ethresh").value)) return true;
  if ($("negs_always").checked) return true;
  return false;
}

function adv_reset(evt) {
  stop_evt(evt);
  if (!adv_changed()) return;
  if (!confirm("Reset the advanced options to the defaults?")) return;
  //reset options
  $("strands_both").checked = true;
  $("min_score").value = 5;
  $("opt_score").checked = false;
  $("use_max_window").checked = false;
  $("max_window").disabled = true;
  $("max_window").value = 200;
  $("ethresh").value = 10;
  $("negs_always").checked = false;
  toggle_class($('adv_opts'), 'modified', false);
  update_discr();
}
