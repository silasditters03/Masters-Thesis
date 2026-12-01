#include <TClass.h>
#include <TCollection.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TKey.h>
#include <TObject.h>

#include <iostream>
#include <string>

namespace inspectqa {

void walk(TObject* object, const std::string& path)
{
  if (auto* dir = dynamic_cast<TDirectory*>(object)) {
    TIter next(dir->GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
      const std::string name = key->GetName();
      const std::string childPath = path + " -> [" + name + "]";
      TClass* type = TClass::GetClass(key->GetClassName());

      if (type && (type->InheritsFrom(TDirectory::Class()) ||
                   type->InheritsFrom(TCollection::Class()))) {
        std::cout << childPath << "  (" << key->GetClassName() << ")\n";
        walk(key->ReadObj(), childPath);
      } else if (name == "m" || name.find("Sig/m") != std::string::npos ||
                 name.find("DCA") != std::string::npos) {
        std::cout << childPath << "  (" << key->GetClassName() << ")\n";
      }
    }
  } else if (auto* list = dynamic_cast<TCollection*>(object)) {
    TIter next(list);
    while (auto* child = next()) {
      const std::string name = child->GetName();
      const std::string childPath = path + " -> [" + name + "]";

      if (child->InheritsFrom(TDirectory::Class()) ||
          child->InheritsFrom(TCollection::Class())) {
        std::cout << childPath << "  (" << child->ClassName() << ")\n";
        walk(child, childPath);
      } else if (name == "m" || name.find("Sig/m") != std::string::npos ||
                 name.find("DCA") != std::string::npos) {
        std::cout << childPath << "  (" << child->ClassName() << ")\n";
      }
    }
  }
}
} // namespace inspectqa

void inspectD0QA(const char* input)
{
  TFile file(input, "READ");
  if (file.IsZombie()) return;

  std::cout << "Opened " << file.GetName() << '\n';

  TObject* task = file.Get("hf-task-d0-dstar");
  if (!task) {
    std::cout << "Top-level contents:\n";
    file.ls();
    return;
  }

  inspectqa::walk(task, "[hf-task-d0-dstar]");
}