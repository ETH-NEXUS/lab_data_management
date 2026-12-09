import { computed, ref } from 'vue'
import { useQueryClient } from '@tanstack/vue-query'
import { useInventoryStockStore } from '~/stores/inventory/InventoryStock'
import {
  INVENTORY_STOCK_PAGES_QUERY_KEY,
  INVENTORY_STOCKS_QUERY_KEY,
  type InventoryMaterialDetail,
  type InventoryStockAdjustmentDirection,
  type InventoryStockListItem,
} from '~/types/inventory'
import { getErrorMessage } from '~/utils/errors'
import { buildStockQuantityChangePayload } from '~/utils/inventoryStockQuantityChange'
import { buildInventoryStockUnitOptions, type InventoryStockUnitOption } from '~/utils/inventoryStockUnitOptions'

type QuantityChangeProps = {
  stock: InventoryStockListItem | null
  materialDetail: InventoryMaterialDetail | null
}

/**
 * Form state for the "add / remove" mode of "Adjust stock": the user adds or
 * removes a quantity in any unit of the material (2 cartons, 12 pieces).
 *
 * The server converts the quantity into the stock unit and applies it to the
 * quantity the stock entry has at that moment.
 *
 * Example props: `{ stock: { id: 14, ... }, materialDetail: { id: 3, units: [...] } }`
 */
export const useInventoryStockQuantityChange = (props: Readonly<QuantityChangeProps>) => {
  const { t } = useI18n()
  const toast = useToast()
  const queryClient = useQueryClient()
  const inventoryStockStore = useInventoryStockStore()

  const isSavingQuantityChange = ref(false)
  const changeDirection = ref<InventoryStockAdjustmentDirection>('add')
  const changeQuantity = ref('')
  const selectedChangeUnitId = ref('')

  const changeUnitOptions = computed<InventoryStockUnitOption[]>(() => {
    return buildInventoryStockUnitOptions(props.stock, props.materialDetail)
  })

  const resetQuantityChangeDraft = (): void => {
    changeDirection.value = 'add'
    changeQuantity.value = ''
    const stockUnitId = props.stock?.stock_unit?.id
    selectedChangeUnitId.value = stockUnitId ? String(stockUnitId) : ''
  }

  /**
   * Sends the change. Returns true when it was saved, so the caller can close the form.
   */
  const saveQuantityChange = async (): Promise<boolean> => {
    const stock = props.stock
    if (!stock || isSavingQuantityChange.value) return false

    const result = buildStockQuantityChangePayload({
      direction: changeDirection.value,
      quantityText: changeQuantity.value,
      unitIdText: selectedChangeUnitId.value,
    })
    if (result.problem !== null) {
      toast.add({
        title: t(`inventory.stock_drawer.quantity_change.toasts.${result.problem}`),
        color: 'warning',
        duration: 2500,
      })
      return false
    }

    isSavingQuantityChange.value = true
    try {
      await inventoryStockStore.adjustStockQuantity(stock.id, result.payload)
      await queryClient.invalidateQueries({ queryKey: INVENTORY_STOCKS_QUERY_KEY })
      await queryClient.invalidateQueries({ queryKey: INVENTORY_STOCK_PAGES_QUERY_KEY })
      toast.add({ title: t('inventory.stock_drawer.quick_adjust.toasts.adjusted'), color: 'success', duration: 2500 })
      return true
    } catch (err: unknown) {
      toast.add({
        title: t('inventory.stock_drawer.quick_adjust.toasts.adjust_failed'),
        description: getErrorMessage(err),
        color: 'error',
        duration: 4000,
      })
      return false
    } finally {
      isSavingQuantityChange.value = false
    }
  }

  return {
    isSavingQuantityChange,
    changeDirection,
    changeQuantity,
    selectedChangeUnitId,
    changeUnitOptions,
    resetQuantityChangeDraft,
    saveQuantityChange,
  }
}
