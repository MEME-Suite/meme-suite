
// set defaults
// configure defaults
var menu_version = "VERSION";
var menu_server_prefix = "";
var menu_site_contact = "";
// install directory defaults
var menu_is_server = false;
var menu_path_prefix = "";

// external files loaded
var menu_path_loaded = false;
var menu_data_loaded = false;
var menu_configure_loaded = false;
var menu_created = false;

// script base
var menu_base = (
  function (filename) {
    var scripts, i, src, src_l, script_l;
    // get all the scripts
    scripts = document.getElementsByTagName('script');
    // try the last script first, as unless this is
    // deferred then it will be the correct one!
    for (i = scripts.length - 1; i >= 0; --i) {
      src = scripts[i].src;
      src_l = src.length;
      fn_l = filename.length;
      if (src.substr(src_l - fn_l) === filename) {
        return src.substr(0, src_l - fn_l);
      }
    }
  }
)("menu.js");

function load_menu(e) {
  // try to load menu_path.js to determine how to make relative links appear
  var head = document.getElementsByTagName('head')[0];

  // this should always exist
  var path_script= document.createElement('script');
  path_script.type= 'text/javascript';
  path_script.src= 'menu-path.js';
  head.appendChild(path_script);

  var data_script = document.createElement('script');
  data_script.type = 'text/javascript';
  data_script.src = menu_base + 'menu-data.js';
  head.appendChild(data_script);

  // when configure has not been run, this may not yet exist
  var subin_script = document.createElement('script');
  subin_script.type = 'text/javascript';
  subin_script.src = menu_base + 'menu-configure.js';
  head.appendChild(subin_script);

  // give up waiting and continue with the defaults after 2 seconds
  setTimeout(function() { menu_configure_loaded = true;  menu_script_loaded();}, 2000);
}

function menu_script_loaded() {
  if (menu_path_loaded && menu_data_loaded && menu_configure_loaded) make_menu();
}

function make_menu() {
  "use strict";
  var i, j;
  var container, topic, subtopics, measure_box, subtopic, link, popup, iframe;
  var closed_arrow, open_arrow;
  var data_topics, data_topic, data_subtopics, data_subtopic;
  if (menu_created) return;
  menu_created = true;
  // check for data
  if (typeof menu_data !== "object" || menu_data === null) return; 
  // get the container
  if (!(container = document.getElementById("menu"))) return;
  // clear out the container
  container.innerHTML = "";
  container.className = "menu_container";
  // make a popup for displaying the information
  popup = document.createElement("div");
  popup.className = "menu_info";
  popup.id = "menu_info";
  container.appendChild(popup);
  // make an iframe for loading download links
  iframe = document.createElement("iframe");
  iframe.className = "menu_frame";
  iframe.name = "_hidden";
  container.appendChild(iframe);

  // loop over topics
  data_topics = menu_data["topics"];
  for (i = 0; i < data_topics.length; i++) {
    data_topic = data_topics[i];
    // make a menu item
    topic = document.createElement("div");
    topic.className = "menu_topic";
    topic["data_info"] = data_topic["info"];
    // add some arrows
    closed_arrow = document.createElement("div");
    closed_arrow.className = "menu_arrow closed";
    closed_arrow.appendChild(document.createTextNode("▶"));
    topic.appendChild(closed_arrow);
    open_arrow = document.createElement("div");
    open_arrow.className = "menu_arrow open";
    open_arrow.appendChild(document.createTextNode("▼"));
    topic.appendChild(open_arrow);
    // add the title
    topic.appendChild(document.createTextNode(data_topic["title"]));
    // add the click handler
    topic.addEventListener('click', menu_toggle, false);
    topic.addEventListener('mouseover', menu_show_info, false);
    topic.addEventListener('mouseout', menu_hide_info, false);
    // add the topic
    container.appendChild(topic);
    // get subtopics
    data_subtopics = data_topic["topics"];
    if (typeof data_subtopics !== "object") continue;
    // process sub-topics
    subtopics = document.createElement("div");
    subtopics.className = "menu_subtopics";
    measure_box = document.createElement("div");

    for (j = 0; j < data_subtopics.length; j++) {
      data_subtopic = data_subtopics[j];
      if (data_subtopic["server"] && !menu_is_server) continue;
      // create the subtopic
      if (data_subtopic["divider"]) {
        subtopic = document.createElement("div");
        subtopic.className = "menu_divider";
      } else {
        if  (data_subtopic["url"]) {
          subtopic = document.createElement("a");
          if (data_subtopic["absolute"]) {
            subtopic.href = data_subtopic["url"];
          } else if (data_subtopic["server"]) {

          } else {
            subtopic.href = menu_path_prefix + data_subtopic["url"];
          }
          if (data_subtopic["target"]) {
            subtopic.target = data_subtopic["target"];
          }
        } else {
          subtopic = document.createElement("div");
        }
        subtopic.className = "menu_subtopic";
        subtopic["data_info"] = data_subtopic["info"];
        subtopic.addEventListener('mouseover', menu_show_info, false);
        subtopic.addEventListener('mouseout', menu_hide_info, false);
      }
      subtopic.appendChild(document.createTextNode(data_subtopic["title"]));
      // add the subtopic
      measure_box.appendChild(subtopic);
    }
    subtopics.appendChild(measure_box);
    container.appendChild(subtopics);
  }
}

function version_string() {
  if (typeof menu_version !== "object" || menu_version === null) return "VERSION";
  return menu_version;

}

function menu_toggle(e) {
  var subtopics;
  subtopics = this.nextSibling;
  if (subtopics && !/\bmenu_subtopics\b/.test(subtopics.className)) {
    subtopics = null;
  }
  if (/\bopen\b/.test(this.className)) {
    this.className = this.className.replace(/\s*\bopen\b/, "");
    if (subtopics) subtopics.style.maxHeight = "0";
  } else {
    this.className += " open";
    if (subtopics) subtopics.style.maxHeight = (subtopics.firstChild.clientHeight + 1) + "px";
  }
  
}

function menu_show_info(e) {
  var popup, rect, myX, myY;
  popup = document.getElementById("menu_info");
  if (!popup) return;
  if (typeof this["data_info"] !== "string") return;
  popup.innerHTML = "";
  popup.appendChild(document.createTextNode(this["data_info"]));
  rect = this.getBoundingClientRect();
  myX = rect.left + ((typeof window.pageXOffset !== "undefined") ?
      window.pageXOffset : document.body.scrollLeft);
  myY = rect.top + ((typeof window.pageYOffset !== "undefined") ?
      window.pageYOffset : document.body.scrollTop);

  popup.style.top = myY + "px";
  popup.style.left = (myX + this.clientWidth + 5) + "px";
  popup.style.visibility = "visible";
}

function menu_hide_info(e) {
  popup = document.getElementById("menu_info");
  if (!popup) return;
  popup.style.visibility = "hidden";
}

window.addEventListener('load', load_menu, false);
