#ifndef XML_HELPER_H
#define XML_HELPER_H

#include <functional>
#include <map>
#include <string>
#include <vector>

#include <libxml/parser.h>
#include <libxml/tree.h>

namespace genie {
namespace rew {
namespace rwutils {

template <typename T, typename Convert>
bool ReadList(xmlNodePtr parent, const char *elementName, std::vector<T> &out,
              Convert convert) {
  out.clear();

  if (!parent)
    return false;

  for (xmlNodePtr node = parent->children; node; node = node->next) {

    if (node->type != XML_ELEMENT_NODE)
      continue;

    if (xmlStrcmp(node->name, BAD_CAST elementName))
      continue;

    xmlChar *content = xmlNodeGetContent(node);

    if (!content)
      continue;

    out.emplace_back(convert(reinterpret_cast<const char *>(content)));

    xmlFree(content);
  }

  return true;
}

template <typename Map, typename KeyConv, typename ValueConv>
bool ReadMap(xmlNodePtr parent, const char *elementName,
             const char *keyAttribute, Map &out, KeyConv keyConv,
             ValueConv valueConv) {
  out.clear();

  if (!parent)
    return false;

  for (xmlNodePtr node = parent->children; node; node = node->next) {

    if (node->type != XML_ELEMENT_NODE)
      continue;

    if (xmlStrcmp(node->name, BAD_CAST elementName))
      continue;

    xmlChar *key = xmlGetProp(node, BAD_CAST keyAttribute);

    if (!key)
      continue;

    xmlChar *value = xmlNodeGetContent(node);

    if (!value) {
      xmlFree(key);
      continue;
    }

    out.emplace(keyConv(reinterpret_cast<const char *>(key)),
                valueConv(reinterpret_cast<const char *>(value)));

    xmlFree(key);
    xmlFree(value);
  }

  return true;
}
template <typename Func>
void ForEachChild(xmlNodePtr parent, const char *childName, Func &&f) {
  for (xmlNodePtr node = parent->children; node; node = node->next) {
    if (node->type != XML_ELEMENT_NODE)
      continue;

    if (xmlStrcmp(node->name, BAD_CAST childName))
      continue;

    f(node);
  }
}
inline xmlNodePtr FindNodeByAttribute(xmlNodePtr root, const char *nodeName,
                                      const char *attribute,
                                      const char *value) {
  for (xmlNodePtr node = root->children; node; node = node->next) {

    if (node->type != XML_ELEMENT_NODE)
      continue;

    if (xmlStrcmp(node->name, BAD_CAST nodeName))
      continue;

    xmlChar *attr = xmlGetProp(node, BAD_CAST attribute);

    if (!attr)
      continue;

    bool match = xmlStrcmp(attr, BAD_CAST value) == 0;
    xmlFree(attr);

    if (match)
      return node;
  }

  return nullptr;
}
} // namespace rwutils
} // namespace rew
} // namespace genie
#endif