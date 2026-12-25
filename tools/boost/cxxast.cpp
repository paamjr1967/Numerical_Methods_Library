// Writes the instantiated functions, classes and variables that are reachable from namespace drv as JSON lines.
// Part of Numerical_Methods_Library. MIT License.
#include "clang/AST/AST.h"
#include "clang/AST/ASTConsumer.h"
#include "clang/AST/ASTContext.h"
#include "clang/AST/RecursiveASTVisitor.h"
#include "clang/Frontend/CompilerInstance.h"
#include "clang/Frontend/FrontendAction.h"
#include "clang/Tooling/Tooling.h"
#include "clang/Tooling/CompilationDatabase.h"
#include "llvm/Support/JSON.h"
#include <deque>
#include <map>
#include <fstream>
#include <iostream>
using namespace clang; using llvm::json::Array; using llvm::json::Object; using llvm::json::Value;
static std::ofstream out;
struct W {
  ASTContext &C; std::map<const void*, int> ids; std::deque<const Decl*> todo; std::map<const Type*, int> tids; Array types; std::set<const Decl*> seen;
  PrintingPolicy PP;
  W(ASTContext &c) : C(c), PP(c.getPrintingPolicy()) { PP.SuppressTagKeyword = true; PP.FullyQualifiedName = true; PP.PrintCanonicalTypes = true; PP.Bool = true; }
  int id(const Decl *d) { d = d->getCanonicalDecl(); auto it = ids.find(d); if (it != ids.end()) return it->second; int k = ids.size() + 1; ids[d] = k; return k; }
  std::string file(const Decl *d) { auto &S = C.getSourceManager(); return S.getFilename(S.getExpansionLoc(d->getLocation())).str(); }
  bool ours(const Decl *d) {
    if (auto *n = dyn_cast<NamedDecl>(d)) if (qn(n).find("drv::") == 0 || qn(n).find("Eigen::") == 0) return true;
    if (auto *f = dyn_cast<FunctionDecl>(d)) if (f->isImplicit() && isa<CXXMethodDecl>(f)) return ours(cast<CXXMethodDecl>(f)->getParent());
    std::string f = file(d); return f.find("/include/boost/") != std::string::npos && f.find("/usr/") != 0 || f.find("drv") != std::string::npos || f.find("algorithms.hpp") != std::string::npos; }
  std::string qn(const NamedDecl *d) { std::string s; llvm::raw_string_ostream o(s); d->printQualifiedName(o); return o.str(); }
  void want(const Decl *d) { if (seen.insert(d->getCanonicalDecl()).second) todo.push_back(d); }
  bool dropped(QualType q) {   // tag types: no data and no behaviour
    q = q.getCanonicalType(); if (q->isPointerType() || q->isReferenceType()) q = q->getPointeeType();
    auto *r = q->getAsCXXRecordDecl(); if (!r || !r->hasDefinition() || r->isLambda()) return false; r = r->getDefinition(); if (!r->isEmpty()) return false;
    std::string n = qn(r); if (n.find("std::integral_constant") == 0 || n.find("boost::math::policies::policy") == 0) return true;
    for (const CXXRecordDecl *k = r; k;) { for (auto *m : k->methods()) if (!m->isStatic() && !isa<CXXConstructorDecl>(m) && !isa<CXXDestructorDecl>(m) && !m->isCopyAssignmentOperator() && !m->isMoveAssignmentOperator()) return false;
      for (auto *x : k->decls()) if (auto *t = dyn_cast<FunctionTemplateDecl>(x)) if (auto *m = dyn_cast<CXXMethodDecl>(t->getTemplatedDecl())) if (!m->isStatic() && !isa<CXXConstructorDecl>(m)) return false;
      if (k->getNumBases()) { auto *b = k->bases_begin()->getType()->getAsCXXRecordDecl(); k = b && b->hasDefinition() ? b->getDefinition() : nullptr; if (k && qn(k).find("std::integral_constant") == 0) k = nullptr; } else k = nullptr; }
    return true; }
  int ty(QualType q) {
    q = q.getCanonicalType().getUnqualifiedType(); const Type *t = q.getTypePtr(); auto it = tids.find(t); if (it != tids.end()) return it->second;
    int k = tids.size(); tids[t] = k; types.push_back(nullptr); Object o; o["s"] = q.getAsString(PP);
    if (auto *b = dyn_cast<BuiltinType>(t)) { o["k"] = b->isBooleanType() ? "b" : b->isFloatingPoint() ? "f" : b->isInteger() ? (b->isUnsignedInteger() ? "u" : "i") : b->isVoidType() ? "v" : "z"; if (!b->isVoidType() && !b->isPlaceholderType() && !b->isDependentType()) o["w"] = (int64_t)C.getTypeSize(q); }
    else if (auto *e = dyn_cast<EnumType>(t)) { o["k"] = "i"; o["w"] = 32; o["enum"] = true; (void)e; }
    else if (q->isAnyPointerType()) { o["k"] = "p"; o["to"] = ty(q->getPointeeType()); o["drop"] = dropped(q); o["c"] = q->getPointeeType().isConstQualified(); }
    else if (q->isReferenceType()) { o["k"] = "r"; o["to"] = ty(q->getPointeeType()); o["drop"] = dropped(q); o["c"] = q->getPointeeType().isConstQualified(); o["rv"] = q->isRValueReferenceType(); }
    else if (auto *a = dyn_cast<ConstantArrayType>(t)) { o["k"] = "a"; o["n"] = (int64_t)a->getSize().getZExtValue(); o["to"] = ty(a->getElementType()); }
    else if (q->isArrayType()) { o["k"] = "a"; o["to"] = ty(C.getAsArrayType(q)->getElementType()); }
    else if (auto *r = q->getAsCXXRecordDecl()) { o["k"] = "c"; o["n"] = qn(r); o["drop"] = dropped(q); o["lambda"] = r->isLambda(); o["ours"] = ours(r); if (ours(r) && !r->isLambda()) { o["id"] = id(r); }
      if (auto *s = dyn_cast<ClassTemplateSpecializationDecl>(r)) { Array ar; targs(s->getTemplateArgs(), ar); o["ta"] = std::move(ar); } }
    else if (auto *f = dyn_cast<FunctionProtoType>(t)) { o["k"] = "fn"; o["ret"] = ty(f->getReturnType()); }
    else if (auto *m = dyn_cast<ComplexType>(t)) { o["k"] = "x"; (void)m; }
    else o["k"] = "?";
    types[k] = std::move(o); return k; }
  void targs(const TemplateArgumentList &L, Array &ar) { for (auto &a : L.asArray()) targ(a, ar); }
  void targ(const TemplateArgument &a, Array &ar) {
    if (a.getKind() == TemplateArgument::Type) ar.push_back(Object{{"t", ty(a.getAsType())}});
    else if (a.getKind() == TemplateArgument::Integral) ar.push_back((int64_t)a.getAsIntegral().extOrTrunc(64).getRawData()[0]);
    else if (a.getKind() == TemplateArgument::Pack) for (auto &b : a.pack_elements()) targ(b, ar);
    else ar.push_back("?"); }
  static Value num(const llvm::APFloat &f) { llvm::APFloat g = f; bool l; g.convert(llvm::APFloat::IEEEdouble(), llvm::APFloat::rmNearestTiesToEven, &l); double d = g.convertToDouble(); char b[64]; snprintf(b, 64, "%a", d); return std::string(b); }
  Value none() { return Array{"none"}; }
  bool hasThisOrParam(const Stmt *s) { return false; }
  Value ref(const ValueDecl *d) {
    Object o; o["id"] = id(d); o["n"] = d->getNameAsString(); o["t"] = ty(d->getType());
    if (auto *v = dyn_cast<VarDecl>(d)) { bool g = v->hasGlobalStorage(); if (g) { o["g"] = 1; if (ours(v)) want(v->getDefinition() ? v->getDefinition() : v); else o["ext"] = qn(v); } }
    return o; }
  void made(QualType q) {   // constructors that are called from inside the standard library
    auto *r = q->getAsCXXRecordDecl(); if (!r || !ours(r) || !r->hasDefinition()) return; r = r->getDefinition(); want(r);
    for (auto *d : r->decls()) { if (auto *k = dyn_cast<CXXConstructorDecl>(d)) { if (!k->isImplicit() && !k->isCopyOrMoveConstructor() && k->isDefined()) { const FunctionDecl *g = nullptr; if (k->hasBody(g)) want(g); } }
      else if (auto *t = dyn_cast<FunctionTemplateDecl>(d)) for (auto *s : t->specializations()) if (isa<CXXConstructorDecl>(s) && s->isDefined()) { const FunctionDecl *g = nullptr; if (s->hasBody(g)) want(g); } } }
  Value fref(const FunctionDecl *f) {
    Object o; o["id"] = id(f); o["n"] = f->getNameAsString();
    const FunctionDecl *def = nullptr; bool has = f->hasBody(def);
    std::string q = qn(f); bool stop = q.find("boost::math::policies::raise_") == 0 || q.find("boost::math::policies::user_") == 0 || q.find("boost::math::policies::detail::raise") == 0;
    if (ours(f) && !stop && (has || f->isDefaulted())) { want(def ? def : f); }
    else { o["ext"] = q; if (q == "std::make_shared" || q == "std::make_unique" || q == "std::allocate_shared") made(f->getTemplateSpecializationArgs()->get(0).getAsType()); if (f->getNameAsString() == "emplace_back") if (auto *m = dyn_cast<CXXMethodDecl>(f)) if (auto *s = dyn_cast<ClassTemplateSpecializationDecl>(m->getParent())) made(s->getTemplateArgs()[0].getAsType());
      if (auto *a = f->getTemplateSpecializationArgs()) { Array ar; targs(*a, ar); o["ta"] = std::move(ar); } }
    Array dr; for (auto *p : f->parameters()) dr.push_back(dropped(p->getType())); o["dr"] = std::move(dr); Array pt; for (auto *p : f->parameters()) pt.push_back(ty(p->getType())); o["pt"] = std::move(pt); o["ret"] = ty(f->getReturnType());
    if (auto *m = dyn_cast<CXXMethodDecl>(f)) { o["cls"] = ty(C.getRecordType(m->getParent())); o["static"] = m->isStatic(); if (m->isCopyAssignmentOperator() || m->isMoveAssignmentOperator()) o["asg"] = m->isDefaulted() ? 1 : 2; }
    if (f->isOverloadedOperator()) o["op"] = getOperatorSpelling(f->getOverloadedOperator());
    return o; }
  Value ex(const Expr *e) {
    if (!e) return none();
    if (auto *x = dyn_cast<ParenExpr>(e)) return ex(x->getSubExpr());
    if (auto *x = dyn_cast<ExprWithCleanups>(e)) return ex(x->getSubExpr());
    if (auto *x = dyn_cast<MaterializeTemporaryExpr>(e)) return ex(x->getSubExpr());
    if (auto *x = dyn_cast<CXXBindTemporaryExpr>(e)) return ex(x->getSubExpr());
    if (auto *x = dyn_cast<SubstNonTypeTemplateParmExpr>(e)) return ex(x->getReplacement());
    if (auto *x = dyn_cast<ConstantExpr>(e)) return ex(x->getSubExpr());
    if (auto *x = dyn_cast<CXXDefaultArgExpr>(e)) return ex(x->getExpr());
    if (auto *x = dyn_cast<CXXDefaultInitExpr>(e)) return ex(x->getExpr());
    if (auto *x = dyn_cast<CXXRewrittenBinaryOperator>(e)) return ex(x->getSemanticForm());
    QualType T = e->getType(); if (T.isNull()) { llvm::errs() << "null type " << e->getStmtClassName() << " "; e->getBeginLoc().print(llvm::errs(), C.getSourceManager()); llvm::errs() << "\n"; return Array{"unk", 0, "null type"}; }
    if (T->isArithmeticType() || T->isEnumeralType()) if (!e->isValueDependent() && !isa<StringLiteral>(e)) {
      Expr::EvalResult R; bool simple = !isa<DeclRefExpr>(e) || !cast<DeclRefExpr>(e)->getDecl()->getType()->isReferenceType();
      if (simple && !e->isLValue() && e->EvaluateAsRValue(R, C, false) && !R.HasSideEffects) {
        if (R.Val.isInt()) { auto v = R.Val.getInt(); llvm::SmallString<32> s; v.toString(s, 10); return Array{T->isBooleanType() ? "bool" : "int", ty(T), std::string(s)}; }
        if (R.Val.isFloat()) return Array{"flt", ty(T), num(R.Val.getFloat())}; } }
    if (e->isTypeDependent() || T->isDependentType()) return Array{"unk", 0, "dependent"};
    int t = ty(T);
    if (auto *x = dyn_cast<IntegerLiteral>(e)) { llvm::SmallString<32> s; x->getValue().toString(s, 10, false); return Array{"int", t, std::string(s)}; }
    if (auto *x = dyn_cast<FloatingLiteral>(e)) return Array{"flt", t, num(x->getValue())};
    if (auto *x = dyn_cast<StringLiteral>(e)) return Array{"str", t, x->isOrdinary() ? x->getString().str() : std::string("?")};
    if (isa<CXXNullPtrLiteralExpr>(e) || isa<GNUNullExpr>(e)) return Array{"null", t};
    if (isa<CXXThisExpr>(e)) return Array{"this", t};
    if (auto *x = dyn_cast<DeclRefExpr>(e)) { if (auto *f = dyn_cast<FunctionDecl>(x->getDecl())) return Array{"fun", t, fref(f)}; if (auto *b = dyn_cast<BindingDecl>(x->getDecl())) if (b->getBinding() && !isa<DeclRefExpr>(b->getBinding())) { }
      return Array{"var", t, ref(x->getDecl())}; }
    if (auto *x = dyn_cast<MemberExpr>(e)) { auto *m = x->getMemberDecl(); if (auto *f = dyn_cast<FunctionDecl>(m)) return Array{"mfun", t, fref(f), ex(x->getBase())}; if (auto *v = dyn_cast<VarDecl>(m)) return Array{"var", t, ref(v)};
      return Array{"mem", t, m->getNameAsString(), ex(x->getBase()), x->isArrow(), ty(m->getType()), id(m)}; }
    if (auto *x = dyn_cast<ArraySubscriptExpr>(e)) return Array{"idx", t, ex(x->getBase()), ex(x->getIdx())};
    if (auto *x = dyn_cast<UnaryOperator>(e)) return Array{"un", t, x->isPostfix() ? "p" + UnaryOperator::getOpcodeStr(x->getOpcode()).str() : UnaryOperator::getOpcodeStr(x->getOpcode()).str(), ex(x->getSubExpr())};
    if (auto *x = dyn_cast<CompoundAssignOperator>(e)) return Array{"asg", t, x->getOpcodeStr().str(), ex(x->getLHS()), ex(x->getRHS()), ty(x->getComputationResultType())};
    if (auto *x = dyn_cast<BinaryOperator>(e)) return Array{x->getOpcode() == BO_Assign ? "asg" : "bin", t, x->getOpcodeStr().str(), ex(x->getLHS()), ex(x->getRHS()), t};
    if (auto *x = dyn_cast<ConditionalOperator>(e)) return Array{"cond", t, ex(x->getCond()), ex(x->getTrueExpr()), ex(x->getFalseExpr()), e->isLValue()};
    if (auto *x = dyn_cast<InitListExpr>(e)) { if (x->isTransparent()) return ex(x->getInit(0)); Array a; for (auto *i : x->inits()) a.push_back(ex(i)); Value fl = nullptr; if (x->hasArrayFiller()) fl = ex(x->getArrayFiller()); if (auto *r = T->getAsCXXRecordDecl()) if (ours(r)) want(r); return Array{"init", t, std::move(a), std::move(fl)}; }
    if (auto *x = dyn_cast<CXXStdInitializerListExpr>(e)) return ex(x->getSubExpr());
    if (isa<ImplicitValueInitExpr>(e) || isa<CXXScalarValueInitExpr>(e)) return Array{"zero", t};
    if (auto *x = dyn_cast<LambdaExpr>(e)) { Array cp; for (auto &c : x->captures()) { Object o; if (c.capturesVariable()) { o["v"] = ref(cast<ValueDecl>(c.getCapturedVar())); o["ref"] = c.getCaptureKind() == LCK_ByRef; } else if (c.capturesThis()) o["this"] = 1; cp.push_back(std::move(o)); }
      size_t k = 0; for (auto *i : x->capture_inits()) { if (k < cp.size()) if (auto *o = cp[k].getAsObject()) if (x->capture_begin()[k].capturesVariable() && cast<VarDecl>(x->capture_begin()[k].getCapturedVar())->isInitCapture()) (*o)["init"] = ex(i); ++k; }
      auto *R = x->getLambdaClass(); Array fs;
      for (auto *d : R->decls()) { if (auto *m = dyn_cast<CXXMethodDecl>(d)) { if (m->getOverloadedOperator() == OO_Call) fs.push_back(fun(m)); } else if (auto *ft = dyn_cast<FunctionTemplateDecl>(d)) for (auto *s : ft->specializations()) if (s->getOverloadedOperator() == OO_Call && s->hasBody()) fs.push_back(fun(s)); }
      return Array{"lambda", t, std::move(cp), std::move(fs)}; }
    if (auto *x = dyn_cast<CXXOperatorCallExpr>(e)) { Array a; for (auto *i : x->arguments()) a.push_back(ex(i)); Value f = nullptr; if (auto *d = x->getDirectCallee()) f = fref(d); return Array{"opcall", t, getOperatorSpelling(x->getOperator()), std::move(f), std::move(a), x->getNumArgs() == 1}; }
    if (auto *x = dyn_cast<CXXMemberCallExpr>(e)) { Array a; for (auto *i : x->arguments()) a.push_back(ex(i)); auto *d = x->getMethodDecl(); if (!d) return Array{"unk", t, "memptr"}; auto *o = x->getImplicitObjectArgument(); return Array{"mcall", t, fref(d), ex(o), std::move(a), o->getType()->isPointerType()}; }
    if (auto *x = dyn_cast<CallExpr>(e)) { Array a; for (auto *i : x->arguments()) a.push_back(ex(i)); if (auto *d = x->getDirectCallee()) return Array{"call", t, fref(d), std::move(a)}; return Array{"icall", t, ex(x->getCallee()), std::move(a)}; }
    if (auto *x = dyn_cast<CXXConstructExpr>(e)) { auto *k = x->getConstructor(); auto *R = k->getParent(); Array a; for (auto *i : x->arguments()) a.push_back(ex(i)); const char *w = k->isCopyConstructor() ? "copy" : k->isMoveConstructor() ? "move" : k->isDefaultConstructor() ? "def" : "";
      bool lv = x->getNumArgs() && x->getArg(0)->isLValue(); Value f = nullptr; bool u = false; if (ours(R) && !R->isLambda()) { want(R); if (!k->isTrivial() || !k->isDefaulted()) { if (!(k->isDefaulted() && *w && std::string(w) != "def")) { f = fref(k); u = true; } } if (k->isDefaulted()) if (std::string(w) == "copy" || std::string(w) == "move") f = nullptr; } (void)u;
      Object io{{"w", w}, {"lv", lv}, {"list", x->isListInitialization()}, {"zi", x->requiresZeroInitialization()}}; return Array{"ctor", t, std::move(f), std::move(a), std::move(io)}; }
    if (auto *x = dyn_cast<CXXInheritedCtorInitExpr>(e)) { auto *k = x->getConstructor(); if (auto *s = k->getInheritedConstructor().getConstructor()) k = s; want(k->getParent()); return Array{"inhctor", t, fref(k)}; }
    if (auto *x = dyn_cast<CastExpr>(e)) { auto K = x->getCastKind(); Value s = ex(x->getSubExpr()); int st = ty(x->getSubExpr()->getType());
      switch (K) { case CK_LValueToRValue: case CK_NoOp: case CK_DerivedToBase: case CK_UncheckedDerivedToBase: case CK_BaseToDerived: case CK_FunctionToPointerDecay: case CK_ConstructorConversion: case CK_UserDefinedConversion: case CK_LValueBitCast: case CK_BuiltinFnToFnPtr: return s; default: break; }
      return Array{"cast", t, x->getCastKindName(), std::move(s), st}; }
    if (auto *x = dyn_cast<CXXThrowExpr>(e)) return Array{"throw", t, ex(x->getSubExpr())};
    if (auto *x = dyn_cast<CXXNewExpr>(e)) return Array{"new", t, ty(x->getAllocatedType()), ex(x->getArraySize() ? *x->getArraySize() : nullptr), ex(x->getInitializer())};
    if (auto *x = dyn_cast<CXXDeleteExpr>(e)) return Array{"int", t, "0"};
    if (auto *x = dyn_cast<PredefinedExpr>(e)) return Array{"str", t, x->getFunctionName() ? x->getFunctionName()->getString().str() : ""};
    if (auto *x = dyn_cast<OpaqueValueExpr>(e)) return ex(x->getSourceExpr());
    if (auto *x = dyn_cast<ArrayInitLoopExpr>(e)) return Array{"ctor", t, nullptr, Array{ex(x->getCommonExpr())}, Object{{"w", "copy"}, {"lv", true}}};
    return Array{"unk", t, e->getStmtClassName()}; }
  Value var(const VarDecl *v) {
    Object o; o["id"] = id(v); o["n"] = v->getNameAsString(); o["t"] = ty(v->getType()); o["const"] = v->getType().isConstQualified(); if (v->isStaticLocal()) { o["static"] = 1; } if (v->isExceptionVariable()) o["exc"] = 1;
    if (v->hasInit()) o["init"] = ex(v->getAnyInitializer());
    if (auto *d = dyn_cast<DecompositionDecl>(v)) { Array b; for (auto *x : d->bindings()) { b.push_back(Object{{"id", id(x)}, {"n", x->getNameAsString()}, {"t", ty(x->getType())}, {"h", x->getHoldingVar() ? id(x->getHoldingVar()) : 0}}); } o["bind"] = std::move(b); }
    return o; }
  Value st(const Stmt *s) {
    if (!s) return none();
    if (auto *x = dyn_cast<CompoundStmt>(s)) { Array a; for (auto *i : x->body()) a.push_back(st(i)); return Array{"block", std::move(a)}; }
    if (auto *x = dyn_cast<DeclStmt>(s)) { Array a; for (auto *d : x->decls()) if (auto *v = dyn_cast<VarDecl>(d)) a.push_back(var(v)); return Array{"decl", std::move(a)}; }
    if (auto *x = dyn_cast<IfStmt>(s)) { Value init = st(x->getInit()); Value cv = x->getConditionVariable() ? var(x->getConditionVariable()) : Value(nullptr); return Array{"if", ex(x->getCond()), st(x->getThen()), st(x->getElse()), std::move(init), std::move(cv)}; }
    if (auto *x = dyn_cast<ForStmt>(s)) return Array{"for", st(x->getInit()), ex(x->getCond()), ex(x->getInc()), st(x->getBody())};
    if (auto *x = dyn_cast<WhileStmt>(s)) return Array{"while", ex(x->getCond()), st(x->getBody())};
    if (auto *x = dyn_cast<DoStmt>(s)) return Array{"do", ex(x->getCond()), st(x->getBody())};
    if (auto *x = dyn_cast<CXXForRangeStmt>(s)) return Array{"range", var(x->getLoopVariable()), ex(x->getRangeInit()), st(x->getBody()), ty(x->getRangeInit()->getType())};
    if (auto *x = dyn_cast<ReturnStmt>(s)) return Array{"ret", ex(x->getRetValue())};
    if (isa<BreakStmt>(s)) return Array{"break"}; if (isa<ContinueStmt>(s)) return Array{"continue"}; if (isa<NullStmt>(s)) return none();
    if (auto *x = dyn_cast<SwitchStmt>(s)) return Array{"switch", ex(x->getCond()), st(x->getBody())};
    if (auto *x = dyn_cast<CaseStmt>(s)) return Array{"case", ex(x->getLHS()), st(x->getSubStmt())};
    if (auto *x = dyn_cast<DefaultStmt>(s)) return Array{"default", st(x->getSubStmt())};
    if (auto *x = dyn_cast<CXXTryStmt>(s)) { Array h; for (unsigned i = 0; i < x->getNumHandlers(); ++i) { auto *c = x->getHandler(i); Value t = nullptr, v = nullptr; if (c->getExceptionDecl()) { t = ty(c->getCaughtType()); v = var(c->getExceptionDecl()); } h.push_back(Array{std::move(t), std::move(v), st(c->getHandlerBlock())}); } return Array{"try", st(x->getTryBlock()), std::move(h)}; }
    if (auto *x = dyn_cast<AttributedStmt>(s)) return st(x->getSubStmt());
    if (auto *x = dyn_cast<LabelStmt>(s)) return Array{"label", x->getDecl()->getNameAsString(), st(x->getSubStmt())};
    if (auto *x = dyn_cast<GotoStmt>(s)) return Array{"goto", x->getLabel()->getNameAsString()};
    if (auto *x = dyn_cast<Expr>(s)) return Array{"expr", ex(x)};
    return Array{"unkst", s->getStmtClassName()}; }
  Value fun(const FunctionDecl *f) {
    Object o; o["k"] = "f"; o["id"] = id(f); o["n"] = f->getNameAsString(); o["q"] = qn(f); o["file"] = file(f); auto &S = C.getSourceManager(); o["line"] = (int64_t)S.getExpansionLineNumber(f->getLocation());
    if (f->isOverloadedOperator()) o["op"] = getOperatorSpelling(f->getOverloadedOperator());
    if (auto *a = f->getTemplateSpecializationArgs()) { Array ar; targs(*a, ar); o["ta"] = std::move(ar); }
    Array ps; for (auto *p : f->parameters()) { Object q; q["id"] = id(p); q["n"] = p->getNameAsString(); q["t"] = ty(p->getType()); q["drop"] = dropped(p->getType()); ps.push_back(std::move(q)); } o["p"] = std::move(ps); o["ret"] = ty(f->getReturnType());
    if (auto *m = dyn_cast<CXXMethodDecl>(f)) { o["cls"] = id(m->getParent()); o["cn"] = m->getParent()->getNameAsString(); o["static"] = m->isStatic(); o["cd"] = m->isConst(); if (m->size_overridden_methods()) o["over"] = id(*m->begin_overridden_methods()); o["defaulted"] = m->isDefaulted(); }
    if (auto *k = dyn_cast<CXXConstructorDecl>(f)) { o["ctor"] = 1; Array in; for (auto *i : k->inits()) { Object q; if (i->isAnyMemberInitializer()) { q["m"] = i->getAnyMember()->getNameAsString(); q["t"] = ty(i->getAnyMember()->getType()); } else if (i->isBaseInitializer()) q["b"] = ty(QualType(i->getBaseClass(), 0)); else q["d"] = 1; q["e"] = ex(i->getInit()); in.push_back(std::move(q)); } o["inits"] = std::move(in); }
    o["body"] = st(f->getBody()); return o; }
  void rec(const CXXRecordDecl *r) {
    r = r->getDefinition(); if (!r) return; Object o; o["k"] = "c"; o["id"] = id(r); o["n"] = r->getNameAsString(); o["q"] = qn(r); o["s"] = C.getRecordType(r).getAsString(PP); o["file"] = file(r); o["line"] = (int64_t)C.getSourceManager().getExpansionLineNumber(r->getLocation());
    if (auto *s = dyn_cast<ClassTemplateSpecializationDecl>(r)) { Array ar; targs(s->getTemplateArgs(), ar); o["ta"] = std::move(ar); }
    Array fs, bs; for (auto *f : r->fields()) { fs.push_back(Object{{"n", f->getNameAsString()}, {"t", ty(f->getType())}, {"id", id(f)}, {"drop", dropped(f->getType())}, {"init", f->hasInClassInitializer() && f->getInClassInitializer() ? ex(f->getInClassInitializer()) : Value(nullptr)}}); }
    for (auto &b : r->bases()) { if (auto *d = b.getType()->getAsCXXRecordDecl()) { bs.push_back(ty(b.getType())); if (ours(d)) want(d); } } o["f"] = std::move(fs); o["b"] = std::move(bs);
    if (r->isEmpty()) for (auto *m : r->methods()) if (m->getOverloadedOperator() == OO_Call && m->hasBody()) want(m);
    if (r->isEmpty()) for (auto *d : r->decls()) if (auto *t = dyn_cast<FunctionTemplateDecl>(d)) for (auto *q : t->specializations()) if (q->getOverloadedOperator() == OO_Call && q->hasBody()) want(q);      // comparisons that the standard library calls
    for (auto *m : r->methods()) if (m->isVirtual() && m->hasBody() && !isa<CXXDestructorDecl>(m)) want(m);
    o["poly"] = r->isPolymorphic(); emit(std::move(o)); }
  void emit(Object o) { Value v(std::move(o)); std::string s; llvm::raw_string_ostream(s) << v; out << llvm::json::fixUTF8(s) << "\n"; }
  void run() {
    struct V : RecursiveASTVisitor<V> { W &w; V(W &x) : w(x) {} bool VisitFunctionDecl(FunctionDecl *f) { if (auto *n = dyn_cast<NamespaceDecl>(f->getDeclContext())) if (n->getName() == "drv" && !f->isDependentContext() && f->hasBody()) w.want(f); return true; } } v(*this);
    for (auto *d : C.getTranslationUnitDecl()->decls()) if (auto *n = dyn_cast<NamespaceDecl>(d)) if (n->getName() == "drv") v.TraverseDecl(n);
    while (!todo.empty()) { auto *d = todo.front(); todo.pop_front();
      if (auto *f = dyn_cast<FunctionDecl>(d)) { const FunctionDecl *g = nullptr; if (f->hasBody(g)) { if (auto *m = dyn_cast<CXXMethodDecl>(g)) if (!m->getParent()->isLambda()) want(m->getParent()); auto v = fun(g); emit(std::move(*v.getAsObject())); } else { Object o{{"k", "f0"}, {"id", id(f)}, {"q", qn(f)}}; emit(std::move(o)); } }
      else if (auto *r = dyn_cast<CXXRecordDecl>(d)) rec(r);
      else if (auto *x = dyn_cast<VarDecl>(d)) { Object o; o["k"] = "v"; o["file"] = file(x); o["q"] = qn(x); o["v"] = var(x); emit(std::move(o)); } }
    Object o{{"k", "types"}, {"types", std::move(types)}}; emit(std::move(o)); }
};
struct Con : ASTConsumer { void HandleTranslationUnit(ASTContext &C) override { if (C.getDiagnostics().hasErrorOccurred()) return; W w(C); w.run(); } };
struct Act : ASTFrontendAction { std::unique_ptr<ASTConsumer> CreateASTConsumer(CompilerInstance &, StringRef) override { return std::make_unique<Con>(); } };
int main(int c, char **v) {   // cxxast source out.jsonl flags...
  std::vector<std::string> fl; for (int i = 3; i < c; ++i) fl.push_back(v[i]);
  out.open(v[2]); tooling::FixedCompilationDatabase db(".", fl); tooling::ClangTool t(db, {std::string(v[1])}); return t.run(tooling::newFrontendActionFactory<Act>().get()); }
